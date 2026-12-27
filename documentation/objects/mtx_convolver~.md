---
Title: mtx_convolver~
description: MIMO convolution
#  matrix, uniform partitions, time-varying, fftw3
categories:
- object
pdcategory: Audio Math
see_also:
inlets:
  1st:
  - type: array3
    description: contains the \(n\times m\times len\) impulse responses of filters connecting every of the \(m\) inputs to every of the \(n\)  outputs
  - type: matrix
    description: \(n\times m\) matrix of gains, i.e. impulse responses with a length of a single sample
  - type: read <symbol>
    description: read the impulse responses from a file containing an array3 or a matrix, preferably with their sampling rate
  - type: ir <float>
    description: sampling rate of the impulse responses in Hz, see below; 0 switches the resampling off
  m:
  - type: signal
    description: multiple input signals that are to be convolved using uniformly partitioned overlap save with the FFT size \(2L\), where the partition length \(L\) that subdivides the total impulse response length \(len\) is controlled by the subpatch [block~] setting in Pd. The object permits amplitude-complementary or power-complementary time-varying updates within an L samples output crossfade
outlets:
  "n":
  - type: signal
    description: multiple output signals of which each is obtained by filtering and summing with the m filters for every input of length L, for the respective output
arguments:
  - type: <float> [<float>]
    description: "number of outputs \\(n\\) and of inputs \\(m\\); a single number is used for both (default: 1, not needed with `-m`)"
  - type: <symbol>
    description: "`-m` option to switch to multichannel input and output connections replacing the individual INs and OUTs"
  - type: <symbol>
    description: "`pow` option to switch from amplitude-complementary to power-complementary crossfades during time-varying updates"
  - type: -ir <float>
    description: "sampling rate of the impulse responses in Hz, e.g. `-ir 44100` (default: 0, no resampling)"
  - type: <symbol>
    description: file name to read the impulse responses from (array3 or matrix)

draft: false
---

## array3
The array3 message is {{<pdmsg array3 "<n>" "<m>" "<len>" "<ir-samples>" >}},
with the linear index $$s+i\times len+o\times m\times len, \qquad \text{indices: } s\dots\text{sample, } i\dots\text{input, } o\dots\text{output}$$
to shape the impulse response (ir) sample sequence.

## matrix
The message {{<pdmsg matrix "<n>" "<m>" "<gains>" >}} is a shortcut for impulse responses that consist of a single sample:
it is the same as {{<pdmsg array3 "<n>" "<m>" 1 "<gains>" >}}.
Rows are outputs and columns are inputs, so the object works as a matrix mixer that crossfades to the new gains.

## read
With {{<pdmsg read "<filename>" >}}, the impulse responses are read from a text file that contains either an array3 or a matrix,
starting with `array3` (or `#array3`) and `matrix` (or `#matrix`), respectively.
This includes the files written by the {{<pdobj matrix >}} object.
The file should preferably end with the sampling rate of the impulse responses, e.g. `, ir 44100`, see below.
A relative file name is searched for in the folder of the patch and in Pd's search paths.

## sampling rate
By default, the samples of the impulse responses are used as they are.
If their sampling rate is known, they are resampled whenever Pd runs at a different one. There are two ways to specify it:
- preferably in the file, by appending `, ir <samplerate>` to the data, e.g. `array3 2 1 128 ... , ir 44100`. It applies to this file only, and versions of the object that do not know it yet ignore it.
- with the argument `-ir` or the message {{<pdmsg ir "<samplerate>" >}}, for array3 messages and for files that do not contain a sampling rate.

The gain and the timing of the filters are kept, and gains given as a matrix are not affected.

Existing files can be extended without changing their data. In a shell (macOS, Linux), the following lines write copies of all arr3 files of a folder to the new folder `with_ir`, provided that all of them were made for 44.1 kHz:
```sh
mkdir -p with_ir
for f in *.arr3; do { cat "$f"; echo ", ir 44100"; } > "with_ir/$f"; done
```

Filters that start abruptly with their first sample become less accurate at high frequencies, because the resampled onset would have to start earlier.
A few zeros at the beginning of the impulse responses avoid this.

## time-varying MIMO convolver
The input signal \\(x_i[s]\\) of the input index \\(i\\) and sample index \\(s\\) is divided by Pd (or its local {{<pdobj "block~" "<L>">}} object's setting) into blocks \\(x_b[s]=x[bL+s]\\) of the length \\(L\\) with the local sample index \\(s=0\dots L\\).  Together with the previous block, it is being \\(2L\\) fast Fourier transformed for real-valued signals, at every DSP cycle indexed by \\(b\\):
$$
 X_{i,b}[k]=\operatorname{rFFT_{2L}}\{[x_{b-1}[0]\dots x_{b-1}[L-1]], [x_{b}[0]\dots x_{b}[L-1]] \}.
$$
The impulse responses \\(h_{i,o,c}[s]\\) for the inlet \\(i=0\dots m-1\\), outlet \\(o=0\dots n-1\\) and current/old \\(c=0,1\\) crossfade index are, after resampling if required, partitioned by {{<pdobj "mtx_convolver~" >}} into blocks of also \\(L\\), using the partition index \\(p=0\dots P-1\\) with \\(P=\lceil\mathrm{len}/L\rceil\\) and Fourier transformed after zero-padding to the size \\(2L\\), and the frequency bin index \\(k=0\dots L\\) is relevant for real-valued signals:
$$
 H_{i,o,p,c}[k]=\operatorname{rFFT_{2L}}\{[h_{i,o,c}[pL],\dots h_{i,o,c}[pL+L-1]], [0,\dots,0]\}.
$$
Cyclic convolution for the output \\(o\\) is obtained via complex-valued multiply accumulate for the relevant frequency bins \\(k=0\dots L\\) across the inputs \\(i=0\dots m-1\\) and partitions \\(p=0\dots P-1\\) for a current/old response set \\(c=0,1\\)
$$
  Y_{o,c}[k]=
             \sum_{i=0}^{m-1}
             \sum_{p=0}^{P-1}
             X_{i,b-p}[k] H_{i,o,p,c}[k].
$$
For every output and current/old, the inverse fast Fourier transform for real-valued signals delivers
$$
  y_{o,c}[s]=\operatorname{riFFT_{2L}} \{Y_{o,c}[k]\},
$$

which, when there is an update, delivers for every output \\(o\\) the linear-convolution output of the length \\(L\\) from crossfading with an \\(L\\) point fade-out window \\(w[n]\\), which starts from the rIFFT sample \\(L\\)

$$
y_{o}[s] = w[s]\thinspace y_{o,c}[s+L]+(1-w[s])\thinspace y_{o,(c+1)\%2}[s+L],
$$

or with the option `pow` for power-complementary output crossfade:
$$
  y_{o}[s]=\sqrt{w[s]}\thinspace y_{o,c}[s+L]+\sqrt{1-w[s]}\thinspace y_{o,(c+1)\%2}[s+L],
$$
or if there is no update and \\(c\\) is the index for the current impulse response set, for \\(s=0\dots L\\),
$$
  y_{o}[s]=\thinspace y_{o,c}[s+L].
$$
The window \\(w[s]\\) is implemented as a Hann window of the length \\(L\\).
