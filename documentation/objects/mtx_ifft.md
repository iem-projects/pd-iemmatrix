---
title: mtx_ifft
description: complex-valued inverse FFT of each matrix row
categories:
- object
pdcategory: Digital Fourier Transformation
see_also:
- mtx_fft
- mtx_rfft
- mtx_rifft
inlets:
  1st:
  - type: matrix
    description: real part of the spectrum, an \(m\times N\) matrix with \(N=2^l\) columns for \(l=2,3,\dots\) (triggers the output)
  2nd:
  - type: matrix
    description: imaginary part of the spectrum, same size as the real part
outlets:
  1st:
  - type: matrix
    description: \(m\times N\) matrix with the real part of the signal
  2nd:
  - type: matrix
    description: \(m\times N\) matrix with the imaginary part of the signal
draft: false
---

Each row is transformed separately:

$$
x[n] = \frac{1}{N}\sum_{k=0}^{N-1} X[k]\, e^{\mathrm{i}\frac{2\pi}{N}kn}
$$

The result is scaled by \(1/N\), so {{< pdobj mtx_ifft >}} exactly reverts {{< pdobj mtx_fft >}}.

**The imaginary part has to be sent first**, even if it is zero:
without an imaginary part of matching size at the 2nd inlet, there is an error and no output.
{{< pdobj mtx_zeros >}} is helpful for creating one.
For purely real-valued signals, {{< pdobj mtx_rifft >}} is the simpler choice.

## Example

| | real part | imaginary part |
|-|-----------|----------------|
| input | {{< pdmsg matrix 1 4 10 -2 -2 -2 >}} | {{< pdmsg matrix 1 4 0 2 0 -2 >}} |
| output | {{< pdmsg matrix 1 4 1 2 3 4 >}} | {{< pdmsg matrix 1 4 0 0 0 0 >}} |
