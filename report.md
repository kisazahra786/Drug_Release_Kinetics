# Drug Release Kinetics from Biomaterial Scaffolds

## Summary
Drug release from a flat scaffold was simulated in Python and compared with four
kinetic models. Higuchi and Korsmeyer-Peppas described the data best. The data
are simulated, not experimental.

## Method
- Scaffold: flat slab, 2 mm thick, releasing from both faces
- Diffusion coefficient: 2e-8 cm2/s; drug loaded: 10 mg (assumed values)
- Data: solution of Fick's second law, every 2 h for 72 h, with random noise
  (standard deviation 0.1 mg), kept non-decreasing
- Models: Zero-Order Q = k0 t; First-Order Q = 100(1 - exp(-k1 t));
  Higuchi Q = kH sqrt(t); Korsmeyer-Peppas Q = 100 k t^n
- Fitting: least squares on linearized forms, using points up to 60% release
- R2 and RMSE calculated on the percentage release scale

## Results
Release reached 47.0% at 24 h, 65.0% at 48 h and 77.8% at 72 h.

![Release profile](figures/release_profile.png)

| Model | R2 | RMSE (%) |
|---|---|---|
| Higuchi | 0.996 | 0.85 |
| Korsmeyer-Peppas (n = 0.51) | 0.996 | 0.86 |
| First-Order | 0.852 | 5.24 |
| Zero-Order | 0.593 | 8.69 |

![Model comparison](figures/model_comparison.png)

![Model error](figures/model_rmse.png)

### Influence of diffusion coefficient (2 mm scaffold, 72 h)
| D (cm2/s) | 5e-9 | 1e-8 | 2e-8 | 5e-8 |
|---|---|---|---|---|
| Release (%) | 40.6 | 57.2 | 77.4 | 96.7 |

![Effect of D](figures/effect_of_diffusion_coefficient.png)

### Influence of thickness (D = 2e-8 cm2/s, 72 h)
| Thickness (mm) | 1 | 2 | 3 | 4 |
|---|---|---|---|---|
| Release (%) | 99.5 | 77.4 | 54.0 | 40.6 |

![Effect of thickness](figures/effect_of_thickness.png)

## Interpretation
Higuchi has the lowest RMSE, but its difference from Korsmeyer-Peppas is too small
to matter. The exponent n = 0.51 is close to 0.5, which indicates Fickian
diffusion in a slab. This is expected, because the data were generated from a
diffusion equation. It checks that the analysis works; it does not prove how a
real scaffold behaves. Zero-Order fits poorly because the release rate falls with
time. Faster diffusion increases release, while greater thickness slows it.
Release depends on D divided by thickness squared, so doubling the thickness has
the same effect as dividing D by four.

## Biomedical applications
- Designing scaffolds that deliver antibiotics or growth factors in tissue repair
- Choosing thickness and material to reach a target release time
- Screening designs before laboratory work

## Limitations
- Simulated data, with no laboratory validation
- Swelling, degradation, drug binding and burst effects are ignored
- D is assumed constant
- Linearized fitting can weight points differently from nonlinear fitting

## Conclusion
For this diffusion-controlled simulation, Higuchi and Korsmeyer-Peppas fit best.
Experiments are needed to test these findings on a real material.

## References
1. Higuchi T. J Pharm Sci. 1961;50:874-875.
2. Ritger PL, Peppas NA. J Control Release. 1987;5:23-36.
3. Siepmann J, Peppas NA. Adv Drug Deliv Rev. 2001;48:139-157.
