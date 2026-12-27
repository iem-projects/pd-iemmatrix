/*
  Uniformly Partitioned, Time-Variant,
  Multichannel-Input-Mulichannel-Output Block Convolution
  (and because signal processing folks like incomprehensible
  abbreviations: UPTVMIMOBC, yeah!)
  for Pure-Data (with cross-faded outputs when updated)

  mtx_convolver~

  useful for all kinds of real-time processes, like
  - virtual acoustic reality,
  - 6dof spatial audio rendering/auralization,
  - convolution reverb,
  - Ambisonic decoding to headphones (binaural),
  - Ambisonic encoding of compact spherical microphone arrays
  - Ambisonic decoding to compact spherical loudspeaker arrays
  - Wave-Field Synthesis processing,
  - dynamic Binaural rendering,
  - Beamforming with loudspeaker or micrphone arrays,
  - adaptive signal processing,
  - frequency response equalization,
  - ...

  For information on usage and redistribution, and for a DISCLAIMER OF ALL
  WARRANTIES, see the file, "LICENSE.txt," in this distribution.

  Franz Zotter
  Hannes Pescoller
  Sourena Mosleh

  Email-address:
  zotter@iem.at
  h.pescoller@kug.ac.at
  sourena.mosleh@student.kug.ac.at

  Institute of Electronic Music and Acoustics (IEM)
  University of Music and Performing Arts Graz
  2024, 2025, 2026
*/

#include "iemmatrix.h"
#include "iemmatrix_stub.h"

#include "mtx_convolver/array.h"
#include "mtx_convolver/convolver.h"

#include <math.h>
#include <stdlib.h>

#if 1
static void _noppost(const void *object, int level, const char *fmt, ...)
{
  (void)object;
  (void)level;
  (void)fmt;
}
# define _debug_logpost _noppost
#else
# define _debug_logpost logpost
#endif

#ifndef CLASS_MULTICHANNEL
# define CLASS_MULTICHANNEL 0
#endif

typedef void (*setmultiout_f)(t_signal **sig, int nchans);

static t_class *mtx_convolver_tilde_class;
static t_class *mtx_convolver_tilde_mclass;

typedef struct _mtx_convolver_tilde {
  t_object  x_obj;
  t_symbol *x_objname;
  setmultiout_f
      x_setmultiout; /* when doing multichannel, this is Pd>=0.54's signal_setmultiout(); otherwise NULL */

  unsigned int ins;  // given/instantiated/mc number of inputs
  unsigned int outs; // given/instantiated number of inputs
  t_sample   **inout_buffers;
  // impulse responses h[out][in][sample]: h_num_outs x h_num_ins x h_len
  t_float   ***h;
  unsigned int h_num_ins;
  unsigned int h_num_outs;
  unsigned int h_len;
  _Bool        coherent_xfade;
  t_canvas    *x_canvas;           // to open array3 file
  conv_data   *conv;               // convolver structure from convolver.h
  t_float    **conv_input_buffer;  // input buffers to call convolver
  t_float    **conv_output_buffer; // output buffers to call convolver
  t_inlet    **x_inlet;            // object's input ports
  t_outlet   **x_outlet;           // object's output ports
  unsigned int blocksize;
  int          set_ir_at_dsp_start; // retarded updated of input IR on dsp start
  /* resampling: the convolver always uses h (see above). While h contains
   * resampled responses, h_orig keeps the ones that were received;
   * otherwise h_orig is 0, and h contains the received ones itself. */
  t_float   ***h_orig;
  unsigned int h_orig_len;
  unsigned int ir_sr; // sampling rate of the received responses, 0=off
  unsigned int ir_default; // ir_sr unless given in the file ('-ir' or 'ir')
  unsigned int sr;    // current sampling rate, 0=unknown yet
} t_mtx_convolver_tilde;

static unsigned int ceildiv(unsigned int a, unsigned int b)
{
  if (b == 0)
    return 0;
  unsigned int c = a / b;
  if (c * b < a)
    return c + 1;
  return c;
}

/* modified Bessel function of the first kind, order 0 (for the Kaiser window) */
static double bessel_i0(double x)
{
  double sum = 1., term = 1.;
  for (int k = 1; term > 1e-12 * sum; k++) {
    term *= (x / (2. * k)) * (x / (2. * k));
    sum += term;
  }
  return sum;
}

/* Kaiser-windowed sinc function for resampling by up/down, e.g. by 160/147
 * from 44.1 kHz to 48 kHz. The new samples lie between the old ones, but only
 * at the fractional positions 0/up, 1/up, 2/up... For each of them, the table
 * has one row: a fractional-delay filter for the 2*halflen old samples around
 * it.
 */
static double *resampling_kernel(unsigned int up, unsigned int down,
                                 int halflen)
{
  const double pi = 3.14159265358979323846, beta = 9.;
  const double ratio  = (double)up / down;
  const double cutoff = (ratio < 1.) ? ratio : 1.;
  double      *kernel = (double *)malloc(sizeof(double) * up * 2 * halflen);
  double      *g      = kernel;
  if (!kernel)
    return 0;
  for (unsigned int frac = 0; frac < up; frac++) {
    for (int k = 0; k < 2 * halflen; k++) {
      double t      = (double)frac / up + halflen - 1 - k; // distance
      double u      = t / halflen;
      double sinc   = (t == 0.) ? 1. : sin(pi * cutoff * t) / (pi * cutoff * t);
      double window = bessel_i0(beta * sqrt(1. - u * u)) / bessel_i0(beta);
      *g++ = sinc * window * cutoff / ratio; // 1/ratio keeps the filter gain
    }
  }
  return kernel;
}

/* return a copy of the impulse responses, resampled by up/down */
static t_float ***resample_responses(t_float ***h, unsigned int outs,
                                     unsigned int ins, int len, int newlen,
                                     unsigned int up, unsigned int down)
{
  // half the kernel length in old samples: 64 zero crossings on each side
  const int halflen = (down > up) ? (int)ceil(64. * down / up) : 64;
  const int ahead   = (long long)halflen * up / down;
  double   *kernel  = resampling_kernel(up, down, halflen);
  t_float ***result;
  if (!kernel)
    return 0;
  result = IEMCONVOLVE(new3DArray)(outs, ins, newlen);
  IEMCONVOLVE(reset3DArray)(result, outs, ins, newlen);
  for (unsigned int out = 0; out < outs; out++) {
    for (unsigned int in = 0; in < ins; in++) {
      const t_float *x = h[out][in];
      t_float       *y = result[out][in];
      for (int n = -ahead; n < newlen; n++) {
        // position of the new sample n, plus halflen, in 1/up old samples
        long long     pos   = (long long)n * down + (long long)halflen * up;
        // the fractional part selects the row, the integer part the samples
        const double *g     = &kernel[(pos % up) * 2 * halflen];
        int           start = (int)(pos / up) - 2 * halflen + 1;
        double        yn    = 0.;
        for (int k = 0; k < 2 * halflen; k++) {
          if (start + k >= 0 && start + k < len)
            yn += g[k] * x[start + k];
        }
        // what rings ahead of the start is added to the first sample
        y[(n > 0) ? n : 0] += yn;
      }
    }
  }
  free(kernel);
  return result;
}

/* resample the impulse responses, if required; returns 1 if they changed */
static int mtx_convolver_resample(t_mtx_convolver_tilde *x)
{
  unsigned int a = x->ir_sr, b = x->sr, newlen;
  t_float   ***h;
  if (!x->h || x->h_orig || !a || !b || (a == b) ||
      (x->h_len < 2)) // single samples are gains
    return 0;
  while (b) { // a becomes the greatest common divisor
    unsigned int c = a % b;
    a              = b;
    b              = c;
  }
  newlen = (unsigned int)ceil((double)x->h_len * x->sr / x->ir_sr);
  h = resample_responses(x->h, x->h_num_outs, x->h_num_ins, x->h_len, newlen,
                         x->sr / a, x->ir_sr / a);
  if (!h) {
    pd_error(x, "[%s] out of memory when resampling", x->x_objname->s_name);
    return 0;
  }
  logpost(x, PD_NORMAL, "[%s] impulse responses resampled from %u Hz to %u Hz",
          x->x_objname->s_name, x->ir_sr, x->sr);
  x->h_orig     = x->h;
  x->h_orig_len = x->h_len;
  x->h          = h;
  x->h_len      = newlen;
  return 1;
}

/* back to the original impulse responses, if resampled; returns 1 if changed */
static int mtx_convolver_discard_resampling(t_mtx_convolver_tilde *x)
{
  if (!x->h_orig)
    return 0;
  IEMCONVOLVE(free3DArray)(x->h, x->h_num_outs, x->h_num_ins);
  x->h      = x->h_orig;
  x->h_len  = x->h_orig_len;
  x->h_orig = 0;
  return 1;
}

/* set the sampling rates of the impulse responses (ir_sr) and of Pd (sr), and
 * resample if they differ; returns 1 if the impulse responses changed */
static int mtx_convolver_set_sr(t_mtx_convolver_tilde *x, unsigned int ir_sr,
                                unsigned int sr)
{
  int changed;
  if ((ir_sr == x->ir_sr) && (sr == x->sr))
    return 0;
  changed  = mtx_convolver_discard_resampling(x);
  x->ir_sr = ir_sr;
  x->sr    = sr;
  return mtx_convolver_resample(x) || changed;
}

static t_int *mtx_convolver_tilde_perform(t_int *w)
{
  t_mtx_convolver_tilde *x       = (t_mtx_convolver_tilde *)w[1];
  const char            *objname = x->x_objname->s_name;
  unsigned int           available_inputs =
      (x->h_num_ins < x->ins) ? x->h_num_ins : x->ins;
  unsigned int available_outputs =
      (x->h_num_outs < x->outs) ? x->h_num_outs : x->outs;
  _debug_logpost(x, PD_DEBUG, "[%s] available ins=%d, outs=%d", objname,
                 available_inputs, available_outputs);
  if (x->conv) {
    _debug_logpost(x, PD_DEBUG, "[%s] processing with existing convolver",
                   objname);
    // Operation: copy input signals, convolve, copy output signals
    for (unsigned int i = 0; i < available_inputs;
         i++) { // copy from inout pd buffers
      t_float  *in    = x->conv_input_buffer[i];
      t_sample *pd_in = x->inout_buffers[i];
      for (unsigned int n = 0; n < x->blocksize; n++) {
        in[n] = (t_float)pd_in[n];
      }
    }
    for (unsigned int i = available_inputs; i < x->h_num_ins;
         i++) { // zeropad of unavailable convolver inputs
      t_float *in = x->conv_input_buffer[i];
      for (unsigned int n = 0; n < x->blocksize; n++) {
        in[n] = (t_float)0;
      }
    }
    if (IEMCONVOLVE(wasCrossFadeRegistered)(x->conv))
      logpost(x, PD_DEBUG, "[%s] have to crossfade to a new IR", objname);
    _debug_logpost(x, PD_DEBUG, "[%s] L=%d, P=%d, ins=%d, outs=%d", objname,
                   x->conv->blocksize, x->conv->num_partitions,
                   x->conv->num_inputs, x->conv->num_outputs);
    _debug_logpost(x, PD_DEBUG, "[%s] conv=%p, inbuf=%p, outbuf=%p", objname,
                   x->conv, x->conv_input_buffer, x->conv_output_buffer);
    IEMCONVOLVE(convProcess)(x->conv, x->conv_input_buffer,
                             x->conv_output_buffer);
    for (unsigned int i = 0; i < available_outputs; i++) {
      t_float  *out    = x->conv_output_buffer[i];
      t_sample *pd_out = x->inout_buffers[i + x->ins];
      for (unsigned int n = 0; n < x->blocksize; n++) {
        pd_out[n] = (t_sample)out[n];
      }
    }
  } else { // DEFAULT: No convolver, deliver zero output signals.
    _debug_logpost(
        x, PD_DEBUG,
        "[%s] NOP with convolver inexistent, zeroing %d outs with blocksize %d",
        objname, x->outs, x->blocksize);
    for (unsigned int i = 0; i < x->outs; i++) {
      t_sample *pd_out = x->inout_buffers[i + x->ins];
      for (unsigned int n = 0; n < x->blocksize; n++) {
        pd_out[n] = (t_sample)0;
      }
    }
  }
  return (w + 2);
}

static void mtx_convolver_init(t_mtx_convolver_tilde *x)
{
  if (x->conv)
    IEMCONVOLVE(freeConvolution)(x->conv);
  x->conv = 0;
  if ((x->blocksize > 0) && (x->h_num_ins > 0) && (x->h_num_outs > 0) &&
      (x->h_len > 0)) {
    unsigned int num_partitions = ceildiv(x->h_len, x->blocksize);
    x->conv = IEMCONVOLVE(initConvolution)(x->blocksize, num_partitions,
                                           x->blocksize, x->h_num_ins,
                                           x->h_num_outs, x->coherent_xfade);
  }
}

static int mtx_convolver_resize(t_mtx_convolver_tilde *x)
{
  const char *objname = x->x_objname->s_name;
  if (x->conv) {
    unsigned int num_partitions = ceildiv(x->h_len, x->blocksize);
    if ((x->conv->blocksize == x->blocksize) &&
        (x->conv->num_partitions == num_partitions) &&
        (x->conv->num_inputs == x->h_num_ins) &&
        (x->conv->num_outputs == x->h_num_outs)) {
      _debug_logpost(x, PD_DEBUG,
                     "[%s] keeping convolver with ins=%d, outs=%d, "
                     "partitions=%d, blocksize=%d",
                     objname, x->conv->num_inputs, x->conv->num_outputs,
                     x->conv->num_partitions, x->conv->blocksize);
      return 0; // keep convolver, it's size is perfect, exit!
    } else {    // resize required, resize buffers and free convolver
      if (x->conv_output_buffer) {
        IEMCONVOLVE(free2DArray)(x->conv_output_buffer, x->conv->num_outputs);
        x->conv_output_buffer = 0;
      }
      if (x->conv_input_buffer) {
        IEMCONVOLVE(free2DArray)(x->conv_input_buffer, x->conv->num_inputs);
        x->conv_input_buffer = 0;
      }
      IEMCONVOLVE(freeConvolution(x->conv));
      x->conv = 0;
      if ((x->blocksize) && (x->h_num_ins) && (x->h_num_outs)) {
        x->conv_input_buffer =
            IEMCONVOLVE(new2DArray)(x->h_num_ins, x->blocksize);
        x->conv_output_buffer =
            IEMCONVOLVE(new2DArray)(x->h_num_outs, x->blocksize);
      }
    }
  } // new convolver:
  if ((x->blocksize) && (x->h_num_ins) && (x->h_num_outs) && (x->h_len)) {
    mtx_convolver_init(x);
    if (x->conv) {
      logpost(x, PD_DEBUG,
              "[%s] re-instantiated convolver with ins=%d, outs=%d, "
              "partitions=%d, blocksize=%d",
              objname, x->conv->num_inputs, x->conv->num_outputs,
              x->conv->num_partitions, x->conv->blocksize);
    }
    if (!x->conv_input_buffer)
      x->conv_input_buffer =
          IEMCONVOLVE(new2DArray)(x->h_num_ins, x->blocksize);
    if (!x->conv_output_buffer)
      x->conv_output_buffer =
          IEMCONVOLVE(new2DArray)(x->h_num_outs, x->blocksize);
  }
  return 1;
}

static void mtx_convolver_tilde_dsp(t_mtx_convolver_tilde *x, t_signal **sp)
{
  unsigned int ins     = x->ins;
  unsigned int outs    = x->outs;
  const char  *objname = x->x_objname->s_name;

#if CLASS_MULTICHANNEL
  if (x->x_setmultiout) {
    // override with num input signals in MC mode
    ins = sp[0]->s_nchans > 0 ? sp[0]->s_nchans : 0;
    logpost(x, PD_DEBUG, "[%s] multichannel mode, in=%u", objname, ins);
    // set number of outs in MC mode
    outs = x->h_num_outs;
    outs = (outs > 0) ? outs : 1;
    logpost(x, PD_DEBUG, "[%s] multichannel mode, outs=%u", objname, outs);
    x->x_setmultiout(&sp[1], outs);
    if ((ins + outs != x->ins + x->outs)) {
      if (x->inout_buffers) {
        free(x->inout_buffers);
        x->inout_buffers = 0;
      }
    }
    x->outs = outs;
    x->ins  = ins;
  } else {
    _debug_logpost(x, PD_DEBUG, "[%s] non-multichannel mode, in=%d, out=%d",
                   objname, ins, outs);
  }
#endif
  if (!x->inout_buffers) {
    x->inout_buffers =
        (t_float **)malloc(sizeof(t_float *) * (x->ins + x->outs));
  }
  x->blocksize = sp[0]->s_n > 0 ? sp[0]->s_n : 0;
  _debug_logpost(x, PD_DEBUG, "[%s] outs=%u, ins=%u, blocksize=%u", objname,
                 outs, ins, x->blocksize);
  if (mtx_convolver_set_sr(x, x->ir_sr, (unsigned int)(sp[0]->s_sr + 0.5)))
    x->set_ir_at_dsp_start = 1;
  int resized;
  resized = mtx_convolver_resize(x); // check if renewed convolver is required

  int n0 = (sp && *sp) ? sp[0]->s_n : 0;
  /* Pd's blocksize might be non-power-of-two, which we don't support */
  if ((n0 <= 0) || ((n0 & (n0 - 1)) != 0)) {
    pd_error(x, "[%s] blocksize must be a power-of-two (have:%d)", objname, n0);
    if (0) {
#if CLASS_MULTICHANNEL
    } else if (x->x_setmultiout) {
      dsp_add_zero(sp[1]->s_vec, sp[1]->s_length * sp[1]->s_nchans);
#endif
    } else {
      for (unsigned int i = 0; i < x->outs; i++) {
        dsp_add_zero(sp[x->ins + i]->s_vec, sp[x->ins + i]->s_n);
      }
    }
    return;
#if CLASS_MULTICHANNEL
  } else if (x->x_setmultiout) {
    for (unsigned int i = 0; i < x->ins; i++) {
      x->inout_buffers[i] = sp[0]->s_vec + i * x->blocksize;
    }
    for (unsigned int i = 0; i < x->outs; i++) {
      x->inout_buffers[x->ins + i] = sp[1]->s_vec + i * x->blocksize;
    }
#endif
  } else {
    for (unsigned int i = 0; i < x->ins + x->outs; i++) {
      x->inout_buffers[i] = sp[i]->s_vec;
    }
  }
  if ((x->set_ir_at_dsp_start) || (resized)) {
    if (x->conv) {
      _debug_logpost(
          x, PD_DEBUG,
          "[%s] convolver has ins=%d, outs=%d, partitions=%d, blocksize=%d",
          objname, x->conv->num_inputs, x->conv->num_outputs,
          x->conv->num_partitions, x->conv->blocksize);
      IEMCONVOLVE(setImpulseResponseZeroPad)(
          x->conv, x->h, x->h_len,
          resized); // init with no xfade when conv was resized
      x->set_ir_at_dsp_start = 0;
    }
  }
  dsp_add(mtx_convolver_tilde_perform, 1, x);
}

static void mtx_convolver_tilde_free(t_mtx_convolver_tilde *x)
{
  if (x->inout_buffers)
    free(x->inout_buffers);
  mtx_convolver_discard_resampling(x);
  if (x->h)
    IEMCONVOLVE(free3DArray)(x->h, x->h_num_outs, x->h_num_ins);
  if (x->conv)
    IEMCONVOLVE(freeConvolution)(x->conv);
  if (x->conv_input_buffer)
    IEMCONVOLVE(free2DArray)(x->conv_input_buffer, x->h_num_ins);
  if (x->conv_output_buffer)
    IEMCONVOLVE(free2DArray)(x->conv_output_buffer, x->h_num_outs);
}

static int mtx_convolver_check(t_mtx_convolver_tilde *x, int argc, t_atom *argv,
                               unsigned int tests)
{
  const char *objname = x->x_objname->s_name;
  int         outputs = (argc > 2) ? atom_getfloat(argv + 0) : 0;
  int         inputs  = (argc > 2) ? atom_getfloat(argv + 1) : 0;
  int         length  = (argc > 2) ? atom_getfloat(argv + 2) : 0;
  if (!tests)
    tests = IEMMATRIX_CHECK_CRIPPLED | IEMMATRIX_CHECK_DIMENSIONS |
            IEMMATRIX_CHECK_SPARSE;
  if ((tests & IEMMATRIX_CHECK_CRIPPLED) && argc < 3) {
    pd_error(x, "[%s] crippled array3", objname);
    return 1;
  }
  if ((tests & IEMMATRIX_CHECK_DIMENSIONS) &&
      ((inputs < 1) || (outputs < 1) || (length < 1))) {
    pd_error(x, "[%s] invalid dimensions %dx%dx%d", objname, inputs, outputs,
             length);
    return 1;
  }
  if ((tests & IEMMATRIX_CHECK_SPARSE) &&
      (inputs * outputs * length > argc - 3)) {
    pd_error(x, "[%s] sparse array3 not yet supported", objname);
    return 1;
  }
  return 0;
}

static void mtx_convolver_tilde_array3(t_mtx_convolver_tilde *x, t_symbol *s,
                                       int argc, t_atom *argv)
{
  const char  *objname = x->x_objname->s_name;
  unsigned int h_num_ins, h_num_outs, h_len;
  int          resized_outs = 0;
  if (argc < 3) {
    logpost(x, PD_ERROR,
            "[%s] %s message must have at least 3 arguments: num_inputs, "
            "num_outputs, ir_len",
            objname, s->s_name);
    return;
  }
  if (mtx_convolver_check(x, argc, argv, 0))
    return;
  h_num_outs = (unsigned int)atom_getfloat(argv);
  h_num_ins  = (unsigned int)atom_getfloat(argv + 1);
  h_len      = (unsigned int)atom_getfloat(argv + 2);
  argv += 3;
  _debug_logpost(x, PD_DEBUG,
                 "[%s] inputs=%d, outputs=%d, ir_len=%d, x->blocksize=%d",
                 objname, h_num_ins, h_num_outs, h_len, x->blocksize);

  mtx_convolver_discard_resampling(x);
  x->ir_sr = x->ir_default;
  if ((h_num_ins != x->h_num_ins) || (h_num_outs != x->h_num_outs) ||
      (h_len != x->h_len)) {
    _debug_logpost(x, PD_DEBUG,
                   "[%s] input array3: re-sizing/setting x->h_num_ins=%u, "
                   "x->h_num_outs=%u, x->h_len=%u",
                   objname, h_num_ins, h_num_outs, h_len);
    if (x->h)
      IEMCONVOLVE(free3DArray)(x->h, x->h_num_outs, x->h_num_ins);
    x->h         = IEMCONVOLVE(new3DArray)(h_num_outs, h_num_ins, h_len);
    x->h_num_ins = h_num_ins;
    if (x->h_num_outs != h_num_outs) {
      resized_outs = 1;
    }
    x->h_num_outs = h_num_outs;
    x->h_len      = h_len;
  }
  for (unsigned int out = 0; out < x->h_num_outs; out++) {
    for (unsigned int in = 0; in < x->h_num_ins; in++) { // store input array
      for (unsigned int i = 0; i < x->h_len; i++) {
        x->h[out][in][i] = (t_float)atom_getfloat(argv++);
      }
    }
  }
  mtx_convolver_resample(x);
  if (x->blocksize) { // if blocksize is already known
    int resized = mtx_convolver_resize(
        x); // check if new convolver needs to be instantiated
    if (x->conv) {
      if (canvas_dspstate) { // if convolver exists+dsp is running update IRs
        _debug_logpost(x, PD_DEBUG,
                       "[%s] attempting IR update with dsp on, ins=%d, "
                       "outs=%d, partitions=%d, blocksize=%d",
                       objname, x->conv->num_inputs, x->conv->num_outputs,
                       x->conv->num_partitions, x->conv->blocksize);
        IEMCONVOLVE(setImpulseResponseZeroPad)(
            x->conv, x->h, x->h_len,
            resized); // init with no xfade if conv was resized, with xfade otherwise
        if (resized_outs) {
          _debug_logpost(x, PD_DEBUG,
                         "[%s] convolver changed, calling dsp startup",
                         objname);
          canvas_update_dsp();
        }
      } else {
        x->set_ir_at_dsp_start = 1;
        _debug_logpost(x, PD_DEBUG,
                       "[%s] ir update postponed to dsp start, dsp is off",
                       objname);
      }
    } else {
      x->set_ir_at_dsp_start = 1;
      _debug_logpost(x, PD_DEBUG,
                     "[%s] ir update postponed to dsp start, convolver missing",
                     objname);
    }
  } else {
    x->set_ir_at_dsp_start = 1;
    _debug_logpost(x, PD_DEBUG,
                   "[%s] ir update postponed to dsp start, blocksize missing",
                   objname);
  }
}

static void mtx_convolver_tilde_matrix(t_mtx_convolver_tilde *x, t_symbol *s,
                                       int argc, t_atom *argv)
{
  t_atom *ap;
  if (iemmatrix_check(x, s, argc, argv, 0))
    return;

  ap = (t_atom *)getbytes((argc + 1) * sizeof(t_atom));
  SETFLOAT(ap + 0, atom_getfloat(argv + 0));
  SETFLOAT(ap + 1, atom_getfloat(argv + 1));
  SETFLOAT(ap + 2, 1);
  memcpy(ap + 3, argv + 2, (argc - 2) * sizeof(t_atom));
  mtx_convolver_tilde_array3(x, s, argc + 1, ap);
  freebytes(ap, (argc + 1) * sizeof(t_atom));
}

/* return the sampling rate, if a file ends with 'ir <samplerate>', or else 0 */
static unsigned int mtx_convolver_file_sr(const t_binbuf *bbuf)
{
  const t_atom *ap = binbuf_getvec(bbuf);
  int           n  = binbuf_getnatom(bbuf);
  if (n > 0 && ap[n - 1].a_type == A_SEMI)
    n--;
  if (n < 2 || ap[n - 2].a_type != A_SYMBOL || ap[n - 1].a_type != A_FLOAT ||
      strcmp(ap[n - 2].a_w.w_symbol->s_name, "ir") ||
      ap[n - 1].a_w.w_float < 1)
    return 0;
  return (unsigned int)(ap[n - 1].a_w.w_float + 0.5);
}

static void mtx_convolver_tilde_read(t_mtx_convolver_tilde *x,
                                     t_symbol              *filename)
{
  const char *objname = x->x_objname->s_name;
  t_binbuf   *bbuf    = binbuf_new();
  t_atom     *ap;
  int         n;
  unsigned int file_sr, ir_default = x->ir_default;
  if (binbuf_read_via_path(bbuf, filename->s_name,
                           canvas_getdir(x->x_canvas)->s_name, 0)) {
    pd_error(x, "[%s] failed to read '%s'", objname, filename->s_name);
  }
  ap = binbuf_getvec(bbuf);
  n  = binbuf_getnatom(bbuf) - 1;

  file_sr = mtx_convolver_file_sr(bbuf);
  if (file_sr) // applies to this file only
    x->ir_default = file_sr;
  if (n > 0 && ap->a_type == A_SYMBOL) {
    if (!strcmp(ap->a_w.w_symbol->s_name, "array3") ||
        !strcmp(ap->a_w.w_symbol->s_name, "#array3")) {
      mtx_convolver_tilde_array3(x, gensym("array3"), n, ap + 1);
    } else if (!strcmp(ap->a_w.w_symbol->s_name, "matrix") ||
               !strcmp(ap->a_w.w_symbol->s_name, "#matrix")) {
      mtx_convolver_tilde_matrix(x, gensym("matrix"), n, ap + 1);
    }
  }
  x->ir_default = ir_default;
  binbuf_free(bbuf);
}

static void mtx_convolver_tilde_ir(t_mtx_convolver_tilde *x, t_floatarg f)
{
  x->ir_default = (f > 0) ? (unsigned int)(f + 0.5) : 0;
  if (mtx_convolver_set_sr(x, x->ir_default, x->sr)) {
    x->set_ir_at_dsp_start = 1;
    canvas_update_dsp();
  }
}

static void *mtx_convolver_tilde_new(t_symbol *s, int argc, t_atom *argv)
{
  t_symbol     *sym_signal = gensym("signal");
  setmultiout_f setmultiout =
      (CLASS_MULTICHANNEL) ? iemmatrix_getpdfun("signal_setmultiout") : 0;
  t_mtx_convolver_tilde *x              = 0;
  t_class               *selected_class = mtx_convolver_tilde_class;

  if (argc > 0 && argv[0].a_type == A_SYMBOL &&
      strcmp(argv[0].a_w.w_symbol->s_name, "-m") == 0) {
    argv++;
    argc--;
    /* want multichannel! */
#if CLASS_MULTICHANNEL
    if (setmultiout)
      selected_class = mtx_convolver_tilde_mclass;
    else {
      int major, minor, bugfix;
      sys_getversion(&major, &minor, &bugfix);
      pd_error(x,
               "[%s] multichannel requested, but iemmatrix is running in "
               "Pd-%d.%d-%d, which doesn't support it",
               s->s_name, major, minor, bugfix);
      return 0;
    }

#else
    pd_error(x, "[%s] has been compiled without multichannel support",
             s->s_name);
    return 0;
#endif
  }

  x            = (t_mtx_convolver_tilde *)pd_new(selected_class);
  x->x_objname = s;

  /* take '-ir <samplerate>' out of the arguments */
  t_atom *args = (t_atom *)getbytes((argc + 1) * sizeof(t_atom));
  int     numargs = argc, n = 0;
  for (int i = 0; i < argc; i++) {
    if (argv[i].a_type == A_SYMBOL &&
        !strcmp(argv[i].a_w.w_symbol->s_name, "-ir")) {
      t_float f = (i + 1 < argc) ? atom_getfloat(argv + i + 1) : 0;
      if (f > 0) {
        x->ir_sr = x->ir_default = (unsigned int)(f + 0.5);
        i++;
      } else
        pd_error(x, "[%s] '-ir' requires a sampling rate", s->s_name);
    } else
      args[n++] = argv[i];
  }
  argc = n;
  argv = args;

  x->x_setmultiout =
      (mtx_convolver_tilde_class == selected_class) ? 0 : setmultiout;
  if (!x->x_setmultiout) {
    if (argc < 1) {
      x->ins = x->outs = 1;
    } else if (argc < 2) {
      int io = (int)atom_getfloat(argv);
      x->ins = x->outs = (io > 1) ? io : 1;
    } else {
      int o   = (int)atom_getfloat(argv + 0);
      int i   = (int)atom_getfloat(argv + 1);
      x->ins  = (i > 1) ? i : 1;
      x->outs = (o > 1) ? o : 1;
    }
    for (unsigned int i = 0; i < x->ins; i++) {
      inlet_new(&x->x_obj, &x->x_obj.ob_pd, sym_signal, sym_signal);
    }
    for (unsigned int i = 0; i < x->outs; i++) {
      outlet_new(&x->x_obj, sym_signal);
    }
  } else {
    inlet_new(&x->x_obj, &x->x_obj.ob_pd, sym_signal, sym_signal);
    outlet_new(&x->x_obj, sym_signal);
  }
  x->x_canvas       = canvas_getcurrent();
  x->coherent_xfade = 1;

  for (int i = 0; i < argc;
       i++) { // use first symbol after argv[0] as init file name
    if (argv[i].a_type == A_SYMBOL) {
      t_symbol *matrix_file = argv[i].a_w.w_symbol;
      if (strcmp(matrix_file->s_name, "pow") != 0) {
        mtx_convolver_tilde_read(x, matrix_file);
        break;
      } else {
        const char *objname = x->x_objname->s_name;
        logpost(x, PD_DEBUG,
                "[%s] activating power-complementary output crossfade",
                objname);
        x->coherent_xfade = 0;
      }
    }
  }
  freebytes(args, (numargs + 1) * sizeof(t_atom));
  return (void *)x;
}

static void mtx_convolver_addmethods(t_class *c)
{
  class_addmethod(c, (t_method)mtx_convolver_tilde_dsp, gensym("dsp"), A_CANT,
                  0);
  class_addmethod(c, (t_method)mtx_convolver_tilde_array3, gensym("array3"),
                  A_GIMME, 0);
  class_addmethod(c, (t_method)mtx_convolver_tilde_array3, gensym("#array3"),
                  A_GIMME, 0);
  class_addmethod(c, (t_method)mtx_convolver_tilde_read, gensym("read"),
                  A_SYMBOL, 0);
  class_addmethod(c, (t_method)mtx_convolver_tilde_matrix, gensym("matrix"),
                  A_GIMME, 0);
  class_addmethod(c, (t_method)mtx_convolver_tilde_ir, gensym("ir"), A_FLOAT,
                  0);
}

void mtx_convolver_tilde_setup(void)
{
  mtx_convolver_tilde_class =
      class_new(gensym("mtx_convolver~"), (t_newmethod)mtx_convolver_tilde_new,
                (t_method)mtx_convolver_tilde_free,
                sizeof(t_mtx_convolver_tilde), CLASS_DEFAULT, A_GIMME, 0);

  mtx_convolver_tilde_mclass = class_new(
      gensym("mtx_convolver~ -m"), (t_newmethod)mtx_convolver_tilde_new,
      (t_method)mtx_convolver_tilde_free, sizeof(t_mtx_convolver_tilde),
      CLASS_MULTICHANNEL, A_GIMME, 0);
  class_sethelpsymbol(mtx_convolver_tilde_mclass, gensym("mtx_convolver~"));

  mtx_convolver_addmethods(mtx_convolver_tilde_class);
  mtx_convolver_addmethods(mtx_convolver_tilde_mclass);
}
void iemtx_convolver__setup(void) { mtx_convolver_tilde_setup(); }
