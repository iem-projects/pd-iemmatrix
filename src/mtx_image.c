/*
 *  iemmatrix
 *
 *  objects for manipulating simple matrices
 *  mostly referring to matlab/octave matrix functions
 *
 * IEM, Graz, Austria
 *
 * For information on usage and redistribution, and for a DISCLAIMER OF ALL
 * WARRANTIES, see the file, "LICENSE.txt," in this distribution.
 *
 */

/* [mtx_image]: show a matrix as a pixel image
 *
 * takes the same messages as [mtx_plot], but the image is a single Tk 'photo'
 * (as used by [iem_image] to show GIF files) instead of a polygon per element
 */
#include "iemmatrix.h"
#include "m_imp.h"
#include "g_canvas.h"
#include <stdio.h>

#define MTX_IMAGE_MAXSIZE 4096

static t_class         *mtx_image_class;
static t_widgetbehavior mtx_image_widget;
/* the behavior of an ordinary object box, used while editing the text */
static const t_widgetbehavior *mtx_image_textwidget;

typedef struct _mtx_image {
  t_object  x_obj;
  t_glist  *x_glist;
  int       x_width, x_height; /* size in pixels (without zoom) */
  int       x_rows, x_cols;
  t_float  *x_data;
  t_symbol *x_colormap; /* table with the colors, or 0 for greyscale */
  int       x_selected;
  int       x_photo;   /* the GUI has a photo for this object */
  int       x_editing; /* shown as an object box to edit the arguments */
  int       x_moved;   /* moved since it was selected */
} t_mtx_image;

/* ------------------------------ colors ------------------------------ */

/* colors are given as in Pd's data structures (and [mtx_plot]):
 * 3 decimal digits (0..9) for red, green, and blue */
static void mtx_image_digits2rgb(t_float f, t_float *rgb)
{
  int c  = (f > 0) ? ((f < 999) ? (int)f : 999) : 0;
  rgb[0] = (c / 100) * (255. / 9.);
  rgb[1] = ((c / 10) % 10) * (255. / 9.);
  rgb[2] = (c % 10) * (255. / 9.);
}

/* 256 colors, linearly interpolated between the elements of the table */
static void mtx_image_palette(t_mtx_image *x, unsigned char palette[256][3])
{
  t_garray *a    = 0;
  t_word   *vec  = 0;
  int       size = 0, i, k;

  if (x->x_colormap) {
    if (!(a = (t_garray *)pd_findbyclass(x->x_colormap, garray_class)))
      pd_error(x, "[mtx_image]: no such table '%s'", x->x_colormap->s_name);
    else if (!garray_getfloatwords(a, &size, &vec))
      size = 0;
  }
  for (i = 0; i < 256; i++) {
    if (size < 1) {
      palette[i][0] = palette[i][1] = palette[i][2] = i;
    } else {
      t_float lo[3], hi[3];
      t_float pos  = i * (size - 1) / 255.;
      int     n    = (int)pos;
      t_float frac = pos - n;
      mtx_image_digits2rgb(vec[n].w_float, lo);
      mtx_image_digits2rgb(vec[(n + 1 < size) ? n + 1 : n].w_float, hi);
      for (k = 0; k < 3; k++)
        palette[i][k] =
            (unsigned char)(lo[k] + frac * (hi[k] - lo[k]) + (t_float)0.5);
    }
  }
}

/* ------------------------------ drawing ------------------------------ */

static void mtx_image_getrect(t_gobj *z, t_glist *glist, int *xp1, int *yp1,
                              int *xp2, int *yp2)
{
  t_mtx_image *x    = (t_mtx_image *)z;
  int          zoom = glist_getzoom(glist);
  if (x->x_editing) {
    mtx_image_textwidget->w_getrectfn(z, glist, xp1, yp1, xp2, yp2);
    return;
  }
  *xp1              = text_xpix(&x->x_obj, glist);
  *yp1              = text_ypix(&x->x_obj, glist);
  *xp2              = *xp1 + x->x_width * zoom;
  *yp2              = *yp1 + x->x_height * zoom;
}

/* fill the photo with the values; called by the GUI queue,
 * so many matrices in a short time only cause a single update */
static void mtx_image_update(t_gobj *z, t_glist *glist)
{
  t_mtx_image  *x = (t_mtx_image *)z;
  unsigned char palette[256][3];
  char         *buf, *p;
  size_t        bufsize;
  int           w, h, i, j;
  int          *column;

  if (!x->x_data || !x->x_photo || !glist_isvisible(glist) || !gobj_shouldvis(z, glist))
    return;

  w       = x->x_width * glist_getzoom(glist);
  h       = x->x_height * glist_getzoom(glist);
  bufsize = (size_t)h * (w * 8 + 3) + 1; /* "{#rrggbb #rrggbb ...} " */
  buf     = (char *)getbytes(bufsize);
  column  = (int *)getbytes(w * sizeof(*column));
  if (buf && column) {
    static const char hex[] = "0123456789abcdef";
    mtx_image_palette(x, palette);
    for (j = 0; j < w; j++)
      column[j] = (int)((double)j * x->x_cols / w);
    for (i = 0, p = buf; i < h; i++) {
      t_float *row =
          x->x_data + (size_t)((double)i * x->x_rows / h) * x->x_cols;
      *p++ = '{';
      for (j = 0; j < w; j++) {
        t_float f = row[column[j]];
        int            v = (f > 0) ? ((f < 1) ? (int)(f * 255 + 0.5) : 255) : 0;
        unsigned char *c = palette[v & 255]; /* NaN must not do any harm */
        int            k;
        *p++ = '#';
        for (k = 0; k < 3; k++) {
          *p++ = hex[c[k] >> 4];
          *p++ = hex[c[k] & 15];
        }
        *p++ = ' ';
      }
      *p++ = '}';
      *p++ = ' ';
    }
    *p = 0;
    sys_vgui("mtximage%lx put {%s}\n", (unsigned long)x, buf);
  }
  if (buf)
    freebytes(buf, bufsize);
  if (column)
    freebytes(column, w * sizeof(*column));
}

static void mtx_image_draw(t_mtx_image *x, t_glist *glist)
{
  int       x1, y1, x2, y2;
  char      tag[64];
  t_canvas *canvas = glist_getcanvas(glist);

  mtx_image_getrect(&x->x_obj.te_g, glist, &x1, &y1, &x2, &y2);
  snprintf(tag, sizeof(tag), "mtximage%lxT", (unsigned long)x);
  sys_vgui("image create photo mtximage%lx -width %d -height %d\n",
           (unsigned long)x, x2 - x1, y2 - y1);
  sys_vgui(".x%lx.c create image %d %d -anchor nw -image mtximage%lx "
           "-tags [list %s]\n",
           (unsigned long)canvas, x1, y1, (unsigned long)x, tag);
  sys_vgui(".x%lx.c create rectangle %d %d %d %d -outline %s "
           "-tags [list %s %sR]\n",
           (unsigned long)canvas, x1, y1, x2, y2,
           x->x_selected ? "blue" : "black", tag, tag);
  glist_drawiofor(glist, &x->x_obj, 1, tag, x1, y1, x2, y2);
  x->x_photo = 1;
  sys_queuegui(x, glist, mtx_image_update);
}

static void mtx_image_erase(t_mtx_image *x, t_glist *glist)
{
  char tag[64];
  snprintf(tag, sizeof(tag), "mtximage%lxT", (unsigned long)x);
  sys_unqueuegui(x);
  glist_eraseiofor(glist, &x->x_obj, tag);
  sys_vgui(".x%lx.c delete %s\n", (unsigned long)glist_getcanvas(glist), tag);
  sys_vgui("image delete mtximage%lx\n", (unsigned long)x);
  x->x_photo = 0;
}

static void mtx_image_vis(t_gobj *z, t_glist *glist, int vis)
{
  if (((t_mtx_image *)z)->x_editing)
    mtx_image_textwidget->w_visfn(z, glist, vis);
  else if (vis)
    mtx_image_draw((t_mtx_image *)z, glist);
  else
    mtx_image_erase((t_mtx_image *)z, glist);
}

static void mtx_image_displace(t_gobj *z, t_glist *glist, int dx, int dy)
{
  t_mtx_image *x = (t_mtx_image *)z;
  x->x_moved     = 1;
  if (x->x_editing) {
    mtx_image_textwidget->w_displacefn(z, glist, dx, dy);
    return;
  }
  x->x_obj.te_xpix += dx;
  x->x_obj.te_ypix += dy;
  if (glist_isvisible(glist)) {
    int  x1, y1, x2, y2;
    char tag[64];
    snprintf(tag, sizeof(tag), "mtximage%lxT", (unsigned long)x);
    mtx_image_getrect(z, glist, &x1, &y1, &x2, &y2);
    sys_vgui(".x%lx.c move %s %d %d\n", (unsigned long)glist_getcanvas(glist),
             tag, dx * glist_getzoom(glist), dy * glist_getzoom(glist));
    glist_drawiofor(glist, &x->x_obj, 0, tag, x1, y1, x2, y2);
    canvas_fixlinesfor(glist, &x->x_obj);
  }
}

static void mtx_image_select(t_gobj *z, t_glist *glist, int state)
{
  t_mtx_image *x = (t_mtx_image *)z;
  x->x_selected  = state;
  x->x_moved     = 0;
  if (x->x_editing)
    mtx_image_textwidget->w_selectfn(z, glist, state);
  else if (glist_isvisible(glist))
    sys_vgui(".x%lx.c itemconfigure mtximage%lxTR -outline %s\n",
             (unsigned long)glist_getcanvas(glist), (unsigned long)x,
             state ? "blue" : "black");
}

/* clicking on the object in edit mode shows the usual object box
 * to edit the arguments, until the object is deselected */
static void mtx_image_activate(t_gobj *z, t_glist *glist, int state)
{
  t_mtx_image *x = (t_mtx_image *)z;
  if (!glist_isvisible(glist) || !gobj_shouldvis(z, glist))
    return;
  if (state) {
    if (x->x_moved) { /* it was dragged, not clicked */
      x->x_moved = 0;
      return;
    }
    if (!x->x_editing) {
      mtx_image_erase(x, glist);
      x->x_editing = 1;
      mtx_image_textwidget->w_visfn(z, glist, 1);
      mtx_image_textwidget->w_selectfn(z, glist, 1);
    }
    mtx_image_textwidget->w_activatefn(z, glist, 1);
  } else if (x->x_editing) {
    mtx_image_textwidget->w_activatefn(z, glist, 0);
    mtx_image_textwidget->w_visfn(z, glist, 0);
    x->x_editing = 0;
    mtx_image_draw(x, glist);
  }
  canvas_fixlinesfor(glist, &x->x_obj);
}

static void mtx_image_delete(t_gobj *z, t_glist *glist)
{
  canvas_deletelinesfor(glist, (t_text *)z);
}

/* ------------------------------ messages ------------------------------ */

static void mtx_image_bang(t_mtx_image *x)
{
  if (glist_isvisible(x->x_glist))
    sys_queuegui(x, x->x_glist, mtx_image_update);
}

static void mtx_image_matrix(t_mtx_image *x, t_symbol *s, int argc,
                             t_atom *argv)
{
  int row, col, n;
  if (iemmatrix_check(x, s, argc, argv, 0))
    return;
  row = atom_getint(argv + 0);
  col = atom_getint(argv + 1);
  if (row < 1 || col < 1) {
    pd_error(x, "[mtx_image]: matrix is empty");
    return;
  }
  if (row * col != x->x_rows * x->x_cols || !x->x_data) {
    t_float *data = (t_float *)getbytes(sizeof(*data) * row * col);
    if (!data) {
      pd_error(x, "[mtx_image]: out of memory");
      return;
    }
    if (x->x_data)
      freebytes(x->x_data, sizeof(*x->x_data) * x->x_rows * x->x_cols);
    x->x_data = data;
  }
  x->x_rows = row;
  x->x_cols = col;
  for (n = 0; n < row * col; n++)
    x->x_data[n] = atom_getfloat(argv + 2 + n);
  mtx_image_bang(x);
}

static void mtx_image_colormap(t_mtx_image *x, t_symbol *s)
{
  x->x_colormap = (s && *s->s_name) ? s : 0;
  mtx_image_bang(x);
}

static int mtx_image_clipsize(t_float f)
{
  return (f > 8) ? ((f < MTX_IMAGE_MAXSIZE) ? (int)f : MTX_IMAGE_MAXSIZE) : 8;
}

static void mtx_image_size(t_mtx_image *x, t_floatarg w, t_floatarg h)
{
  int vis = glist_isvisible(x->x_glist)
            && gobj_shouldvis(&x->x_obj.te_g, x->x_glist);
  if (x->x_editing) /* do not interfere with the user */
    return;
  if (vis)
    mtx_image_erase(x, x->x_glist);
  x->x_width  = mtx_image_clipsize(w);
  x->x_height = mtx_image_clipsize(h);
  /* save the new size with the patch */
  binbuf_clear(x->x_obj.te_binbuf);
  binbuf_addv(x->x_obj.te_binbuf, "sii", gensym("mtx_image"), x->x_width,
              x->x_height);
  canvas_dirty(x->x_glist, 1);
  if (vis) {
    mtx_image_draw(x, x->x_glist);
    canvas_fixlinesfor(x->x_glist, &x->x_obj);
  }
}

static void mtx_image_free(t_mtx_image *x)
{
  sys_unqueuegui(x);
  /* closing the window does not erase the objects within */
  if (x->x_photo)
    sys_vgui("catch {image delete mtximage%lx}\n", (unsigned long)x);
  if (x->x_data)
    freebytes(x->x_data, sizeof(*x->x_data) * x->x_rows * x->x_cols);
}

static void *mtx_image_new(t_floatarg w, t_floatarg h)
{
  t_mtx_image *x = (t_mtx_image *)pd_new(mtx_image_class);
  x->x_glist     = (t_glist *)canvas_getcurrent();
  x->x_width     = mtx_image_clipsize((w > 0) ? w : 150);
  x->x_height    = mtx_image_clipsize((h > 0) ? h : x->x_width);
  x->x_rows = x->x_cols = 0;
  x->x_data             = 0;
  x->x_colormap         = 0;
  x->x_selected         = 0;
  x->x_photo            = 0;
  x->x_editing          = 0;
  x->x_moved            = 0;
  return (x);
}

void mtx_image_setup(void)
{
  mtx_image_class = class_new(gensym("mtx_image"), (t_newmethod)mtx_image_new,
                              (t_method)mtx_image_free, sizeof(t_mtx_image), 0,
                              A_DEFFLOAT, A_DEFFLOAT, 0);
  class_addbang(mtx_image_class, mtx_image_bang);
  class_addmethod(mtx_image_class, (t_method)mtx_image_matrix, gensym("matrix"),
                  A_GIMME, 0);
  class_addmethod(mtx_image_class, (t_method)mtx_image_colormap,
                  gensym("colormap"), A_DEFSYM, 0);
  class_addmethod(mtx_image_class, (t_method)mtx_image_size, gensym("size"),
                  A_FLOAT, A_FLOAT, 0);

  mtx_image_textwidget          = mtx_image_class->c_wb;
  mtx_image_widget.w_getrectfn  = mtx_image_getrect;
  mtx_image_widget.w_displacefn = mtx_image_displace;
  mtx_image_widget.w_selectfn   = mtx_image_select;
  mtx_image_widget.w_activatefn = mtx_image_activate;
  mtx_image_widget.w_deletefn   = mtx_image_delete;
  mtx_image_widget.w_visfn      = mtx_image_vis;
  mtx_image_widget.w_clickfn    = 0;
  class_setwidget(mtx_image_class, &mtx_image_widget);
}

void iemtx_image_setup(void) { mtx_image_setup(); }
