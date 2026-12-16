# Does Unruh Radiation Generate Inertia?

Henry Arellano-Peña · Version 2 · 16 December 2026

This directory contains the source transcript and numerical checks for *Does Unruh Radiation Generate Inertia? Momentum uncertainty, horizon distance and the Planck mass*. It is independent of the other studies in this repository.

## Source record

[Unruh_radiation.txt](Unruh_radiation.txt) is the undated transcript attributed to M. E. McCulloch in reference [1]. The timestamps run from 0:07 to 8:37. The copy preserves the supplied wording, transcription errors, timestamps and line endings. The transcript contains no verified episode title, release date or recording URL. The article uses a descriptive title in brackets. Consult the timed passages for the speaker’s statements and the equations of the paper for their mathematical reconstruction.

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
| `Unruh_radiation.txt` | `23e48c18bd9459e3e97d79cb90293f5b142aa63f25c66653af5598c0902e42dd` |
| `verify.py` | `3e11085674d149bcbea2df53788a96ea45bd47ba25bc534cab12e85d2317c0b4` |
| `verification_output.txt` | `3b2ac05e62dfaa5b47aa50fc27741f66d0a37ada8f2c5867390f231081864cba` |

## Attribution

© 2026 Henry Arellano-Peña. The article and verification code are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The third-party transcript is excluded from that license. Rights in the source presentation remain with its respective rights holder.
