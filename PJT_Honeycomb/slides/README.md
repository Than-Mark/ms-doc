# HC continuum derivation: four Beamer slides

Compile the editable source with XeLaTeX:

```bash
xelatex HC_continuum_slides.tex
xelatex HC_continuum_slides.tex
```

The revised deck has two derivation slides and two numerical-results slides. It inserts the original color figures directly, with no recoloring or cropping.

The source uses Times New Roman when available, otherwise Liberation Serif, with Latin Modern Math. Install either text font and a standard TeX Live distribution containing Beamer, fontspec and unicode-math. The PDF is already compiled and ready for presentation.

Files included:

- HC_continuum_slides.tex: four-slide Beamer source.
- manuscript_comparison.png: original color spectrum-comparison figure.
- phase_diagram.png: original color linear-stability map.
- README.md: build instructions and conventions.

The slides use number-density normalization, integral rho=N. In the probability-density convention used earlier in the conversation, divide both rho and P_th by N; the eigenvalue matrix is unchanged. Dr denotes angular diffusivity. For the manuscript convention sqrt(D_theta)*xi with noise covariance 2 delta, Dr=D_theta. For standard unit-normalized white noise with amplitude sqrt(D_theta), Dr=D_theta/2. The reported manuscript calculation uses Dr=0.01 and also checks Dr=0.005.

Content sources: HCprl_rev2.pdf, model equations and Fig.1, and Lu et al., Chinese Physics Letters 43, 060002 (2026), kinetic/Fourier approach. The numerical data come from the HC continuum calculations completed in this conversation (hc_manuscript_test.zip and hc_phase_diagram.zip). The conclusion concerns the tanh-regularized deterministic-perception mean-field closure. The stability map does not reproduce the observed honeycomb phase boundary.
