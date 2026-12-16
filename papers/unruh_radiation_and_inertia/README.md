# Does Unruh Radiation Generate Inertia?

Henry Arellano-Peña · Version 2 · 16 December 2026

This directory contains the source links and numerical checks for *Does Unruh Radiation Generate Inertia? Momentum uncertainty, horizon distance and the Planck mass*. It is independent of the other studies in this repository.

## Source record

Mike McCulloch, [*Unruh Radiation Makes Mass*](https://www.youtube.com/watch?v=t88Ffa1RqPA), Mike McCulloch YouTube channel, 16 December 2026, 8 min 54 s. Reference [1] cites this presentation. Its YouTube transcript has 66 timestamped entries from 0:07 to 8:37. The equations in the article reconstruct the argument from the sequence of claims. The captions contain transcription errors in several technical terms.

| Table 1 | Passage |
|---|---|
| [0:38–2:47](https://www.youtube.com/watch?v=t88Ffa1RqPA&t=38s) | Acceleration and the rear horizon |
| [2:48–3:43](https://www.youtube.com/watch?v=t88Ffa1RqPA&t=168s) | Magnitude of the thermal effect |
| [3:43–4:42](https://www.youtube.com/watch?v=t88Ffa1RqPA&t=223s) | From momentum spread to impulse |
| [4:42–5:44](https://www.youtube.com/watch?v=t88Ffa1RqPA&t=282s) | Half a Planck length and the assigned duration |
| [5:51–6:59](https://www.youtube.com/watch?v=t88Ffa1RqPA&t=351s) | Horizon distance and the assigned position spread |
| [6:59–8:37](https://www.youtube.com/watch?v=t88Ffa1RqPA&t=419s) | Inertial response and the Planck mass |

## Reproduce the calculations

Run the following commands in this directory with Python 3. The reference run used Python 3.12.16, NumPy 2.3.5 and SciPy 1.17.0.

```sh
python -m pip install numpy==2.3.5 scipy==1.17.0
python verify.py
```

[verify.py](verify.py) works offline once the dependencies are installed. It evaluates the SI acceleration and pressure scales, the momentum translations, the Gaussian tail, the Airy moments, the LEP radii, the two historical pressure coefficients and the frequency response. For Table 5 the script normalizes the truncated Airy state by quadrature, adds the separated cosine profile and solves the second-moment constraint before rescaling to the physical mean.

[verification_output.txt](verification_output.txt) records a successful run. Compare numerical values at the precision of the printed tables. The last digits can vary between numerical libraries. The script generates theoretical comparisons and uses no experimental data.

## File integrity

The SHA-256 digests refer to the original bytes in the repository.

| File | SHA-256 |
|---|---|
| `verify.py` | `3e11085674d149bcbea2df53788a96ea45bd47ba25bc534cab12e85d2317c0b4` |
| `verification_output.txt` | `3b2ac05e62dfaa5b47aa50fc27741f66d0a37ada8f2c5867390f231081864cba` |

## Attribution

© 2026 Henry Arellano-Peña. The article and verification code are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The source video and its captions retain their own rights and are excluded from that license.
