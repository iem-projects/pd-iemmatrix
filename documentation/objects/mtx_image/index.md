---
title: mtx_image
description: show a matrix as a pixel image
categories:
- object
pdcategory: General
see_also:
- mtx_plot
- mtx_show
- mtx_print
arguments:
- type: <width> <height>
  description: size of the image in pixels
inlets:
  1st:
  - type: matrix
    description: matrix to display
  - type: colormap <symbol>
    description: name of a table with the colors, or greyscale if there is no name
  - type: size <float> <float>
    description: width and height of the image in pixels
  - type: bang
    description: draw again, e.g. after changing the color table
---

Displays a matrix as an image, with the first row at the top and the first column on the left.
The values are clamped to the range \([0, 1]\), from black (0) to white (1).

The matrix is stretched to the size of the image.
This size is given in pixels (width, height) and does not depend on the size of the matrix (rows, columns).
As it is drawn as a single image, `[mtx_image]` is a lot faster than {{< pdobj mtx_plot >}} and also suits large matrices and moving images.

## Colors

After {{< pdmsg colormap "<table>" >}}, the colors are taken from a table: its first value is the color for 0, its last one for 1, and the colors between them are interpolated.
As in {{< pdobj mtx_plot >}}, each color is a number with 3 digits for red, green, and blue, e.g. 900 for red, 9 for blue, and 999 for white.

## Example

The help patch shows a small matrix, a color table, random values, and the running spectrogram of a frequency-modulated sine:

![help patch of mtx_image with four examples: a small greyscale matrix, a color table, noise, and a running spectrogram](mtx_image-help.pd.svg)
