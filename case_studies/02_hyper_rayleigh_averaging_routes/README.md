# 02 Hyper-Rayleigh averaging by independent routes

The study re-derives the hyper-Rayleigh amplitude and the depolarization ratio of all
150 reconstructed tensors (four static levels of theory plus the 1064 nm response, 30
molecules each) by routes that share no code beyond the tensor: the closed-form
contraction with the isotropic fourth- and sixth-rank averages of the polarization
direction, and a product quadrature over the sphere. It then checks the reconstruction
against the frame it was printed in and against a quantity Gaussian computed itself,
and finally runs the same contraction on three tensors whose averages are known
analytically.

It validates claim C4 (the HRS observables are built from the full Cartesian tensor and
agree across independent routes) and claim C5 (full Kleinman symmetry is not imposed on
the frequency-dependent tensor).

Run it with:

```bash
python case_studies/02_hyper_rayleigh_averaging_routes/run.py
```
