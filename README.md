# Perceptual Audio Codec (MATLAB)

A standalone 48 kHz mono AAC-style perceptual audio codec written in MATLAB, comparing a baseline simultaneous-masking psychoacoustic model (PAM) against an improved model incorporating forward temporal masking (post-masking).

## Key Features

- **Time-Frequency Transform:** 2048-sample MDCT with a 1024-sample hop (50% overlap-add) at 48 kHz.
- **Psychoacoustic Modeling (25 Bark Bands):**
  - **Baseline PAM:** Simultaneous masking combining the threshold in quiet ($T_q$) with frequency-domain spreading functions.
  - **Improved PAM:** Extends the baseline with causal forward temporal masking (50–200 ms auditory recovery window) to elevate post-transient thresholds and reallocate bits to exposed frequency bands.
- **Rate Control & Quantization:** Budget-capped variable bitrate (VBR) loop with a bit reservoir targeting 64, 96, and 128 kb/s, plus a `global_gain` safety floor to prevent quantizer clipping on high-energy spectral peaks.
- **Entropy Coding & Decoupled Bitstream:** Golomb-Rice coding packed into self-contained `.paac` binary files. `encode_codec.m` and `decode_codec.m` operate independently with no shared workspace state.

## Repository Structure

```text
.
├── encode_codec.m          # Standalone encoder (.wav -> .paac)
├── decode_codec.m          # Standalone decoder (.paac -> .wav)
├── run_experiments.m       # Batch evaluation runner and masking plot generator
├── audio_48k/              # Input 48 kHz mono 16-bit test clips (speech, harpsichord, castanets)
└── outputs/                # Encoded .paac bitstreams, decoded .wav files, and masking comparison plot
