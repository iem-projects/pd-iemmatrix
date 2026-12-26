---
title: "Multichannel audio and Ambisonics (AES 2026 workshop)"
# the lower the weight, the earlier it is sorted
weight: 20
draft: false
---

The patches of the AES 2026 workshop on multichannel audio in Pd are available at
**https://git.iem.at/workshops/aes26_pd**

They use `iemmatrix` for:

- encoding and decoding higher-order Ambisonics
- binaural playback with head tracking
- a room encoder
- a 2x2 reverb with {{< pdobj "mtx_convolver~" >}}

To get all the patches, download the repository or clone it:

```sh
git clone https://git.iem.at/workshops/aes26_pd.git
```
