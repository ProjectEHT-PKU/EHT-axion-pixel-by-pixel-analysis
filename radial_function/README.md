# Kerr Superradiant Axion Radial Wavefunction Generator

Standalone C99 solver for the $|nlm\rangle = |211\rangle$ superradiant scalar radial wavefunction $R(r)$ on a Kerr background via Leaver's continued-fraction series expansion.

To avoid coordinate-singularity cancellation errors near the event horizon $r_+$, `Function_R_regular` computes the horizon-smooth factor $R_{\mathrm{reg}}(r)$ defined by

$$R(r) = \left(\frac{r - r_+}{r - r_-}\right)^{-i\sigma} R_{\mathrm{reg}}(r),$$

and `print_cable_complex` exports four-column headerless CSV tables $(\alpha, r, |R_{\mathrm{reg}}(r)|/R_{\max}, \arg R_{\mathrm{reg}}(r))$ with exterior-only normalization $R_{\max} = \max_{r \ge r_+} |R_{\mathrm{reg}}(r)|$ and continuously unwrapped phase, consumed directly by `RAPTOR`.

## Build, Test, and Generate Tables

Run from inside `radial_function/` (so the eigenfrequency tables under `source/` are located relative to the working directory):

```bash
cd radial_function
make test test-sanitize
make all
./build/radial /path/to/inputs/radial
```

The last command writes both production tables expected by `configs/experiment.yaml`:

- `result_a=0.9375_l1m1.txt` ($a = 0.9375$, $\alpha = 0.10\text{–}0.31$)
- `result_a=0.99_l1m1.txt` ($a = 0.99$, $\alpha = 0.30\text{–}0.44$)
