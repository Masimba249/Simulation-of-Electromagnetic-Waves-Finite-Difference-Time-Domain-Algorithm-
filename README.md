# Simulation of Electromagnetic Waves: Finite-Difference Time-Domain (FDTD) Algorithm

The finite-difference time-domain (FDTD) method, also called the Yee method, is a computational electrodynamics technique. It solves Maxwell's curl equations directly in the time domain on a staggered space–time grid. This repository contains a MATLAB implementation that:

1. Simulates a **1-D Gaussian pulse** hitting a **dielectric slab** (εr = 12, thickness 0.3048 m) and computes its **reflectance, transmittance and energy conservation** spectra from 0 to 10 GHz.
2. Runs a **2-D TE-mode (Ex, Ez, Hy) simulation** of a parallel-plate region with two metal (PEC) strips, and animates the Ex field as a surface plot.

| File | Contents |
|---|---|
| [Model.m](Model.m) | MATLAB source code (1-D + 2-D FDTD) |
| [FDTD Program.docx](FDTD%20Program.docx) | Full written report (theory, method, discussion) |
| [Results1.jpg](Results1.jpg) | Reflectance / transmittance spectrum (MATLAB output) |
| [Results2.jpg](Results2.jpg) | 2-D Ex field surface (MATLAB output) |
| [images/](images/) | Flow diagram and validation plot used in this README |

---

## 1. Theory

FDTD is built on two of Maxwell's curl equations in a source-free, linear medium.

**Faraday's law.** A changing electric field produces a magnetic field:

$$\nabla \times \mathbf{E} = -\mu \frac{\partial \mathbf{H}}{\partial t}$$

**Ampère's law (no current).** A changing magnetic field produces an electric field:

$$\nabla \times \mathbf{H} = \varepsilon \frac{\partial \mathbf{E}}{\partial t}$$

On the Yee grid, E and H are offset by half a cell in space and half a step in time. Central differences then give leap-frog update equations. In 1-D with a normalised magnetic field $\tilde{H} = \sqrt{\mu_0/\varepsilon_0}\,H$, which is the form used in `Model.m`:

$$\tilde{H}_x^{\,t+\Delta t/2}(k) = \tilde{H}_x^{\,t-\Delta t/2}(k) + \frac{c_0\Delta t}{\mu_r(k)}\,\frac{E_y^{\,t}(k+1) - E_y^{\,t}(k)}{\Delta z}$$

$$E_y^{\,t+\Delta t}(k) = E_y^{\,t}(k) + \frac{c_0\Delta t}{\varepsilon_r(k)}\,\frac{\tilde{H}_x^{\,t+\Delta t/2}(k) - \tilde{H}_x^{\,t+\Delta t/2}(k-1)}{\Delta z}$$

**Stability (Courant–Friedrichs–Lewy condition).** The time step must be small enough that a wave cannot cross more than one cell per step:

$$\Delta t \le \frac{1}{c\sqrt{\frac{1}{\Delta x^2}+\frac{1}{\Delta y^2}+\frac{1}{\Delta z^2}}}$$

The 1-D code uses $\Delta t = \Delta z / (2c_0)$, a Courant number of 0.5, so a wave moves exactly one cell every two time steps.

---

## 2. Method / Program Flow

![Program flow diagram](images/flow_diagram.png)

### 1-D simulation steps
1. **Grid.** The resolution is set by the shortest wavelength (`NRes = 20` cells per wavelength). The cell size is then snapped so the slab is exactly 27 cells thick.
2. **Materials.** Free space everywhere, except a slab with εr = 12 and μr = 1 in cells 37–63.
3. **Source.** A Gaussian pulse injected with a **total-field / scattered-field (TF/SF)** source at cell 10. Paired E and H terms make it travel in one direction only.
4. **Boundaries.** A **perfect absorbing boundary condition** at both ends. Because the Courant number is 0.5, storing each boundary field from two steps back cancels outgoing waves exactly.
5. **Spectra.** A running discrete Fourier transform of the reflected field (cell 1), the transmitted field (cell Nz) and the source, computed at 24,001 frequencies. Then R = |REF/SRC|² and T = |TRN/SRC|².

### 2-D simulation steps
- Staggered Ex, Ez and Hy arrays, 67 × 110 cells.
- A Gaussian-in-time Ex source on the plane j = 4.
- First-order **Mur absorbing boundaries** on the z-ends and PEC (Ez = 0) walls on the x-edges.
- Two PEC strips at x-index 22 and 44, from z-index 4 to 7.
- 4,501 time steps, with the field shown via `mesh(Ex)`.

---

## 3. Simulation Parameters (Numerical Values)

All values below are computed from `Model.m` exactly as written.

### 1-D model
| Parameter | Symbol | Value |
|---|---|---|
| Speed of light | c₀ | 299,792,458 m/s |
| Design wavelength (as coded) | λ | 0.23234 m |
| Resolution | NRes | 20 cells / λ |
| Cell size (after snapping) | Δz | 0.011289 m (11.29 mm) |
| Slab thickness (critical dimension) | d_c | 0.3048 m = 27 cells |
| Slab permittivity / refractive index | εr / n | 12 / 3.464 |
| Total grid size | Nz | 110 cells (1.242 m) |
| Slab location | — | cells 37 – 63 |
| Source location | nz_src | cell 10 |
| Time step | Δt | 1.8828 × 10⁻¹¹ s (18.83 ps) |
| Gaussian pulse width | τ | 50 ps (0.5 / f_max, f_max = 10 GHz) |
| Pulse delay | t₀ | 250 ps (5τ) |
| Grid transit time | t_prop | 7.704 ns |
| Total simulated time | T | 39.12 ns (12τ + 5 t_prop) |
| Number of iterations | STEPS | **2,078** |
| Frequency points | NFREQ | 24,001 (0 – 10 GHz, Δf ≈ 416.7 kHz) |

### 2-D model
| Parameter | Value |
|---|---|
| Plate separation / length / strip width | d = 0.05 m, L = 0.1 m, w = 0.03 m |
| Cell size | Δx = 0.7495 mm, Δz = 11.29 mm |
| Grid | Nx × Nz = 67 × 110 |
| PEC strip positions | x-index 22 and 44, z-index 4 → 7 |
| Time steps | 4,501 |

---

## 4. Results

### 4.1 Reflectance, transmittance and energy conservation (1-D)

![Reflectance and transmittance vs frequency](Results1.jpg)

*Figure 1. MATLAB output: reflectance (blue), transmittance (red) and R + T (green) from 0 to 10 GHz.*

The slab acts as a **Fabry–Pérot resonator**. Waves bouncing between its two faces interfere constructively or destructively, so transmittance swings between nearly 1 and about 0.28, with reflectance doing the opposite. In other words, the slab is **frequency selective**. Below about 2 GHz, **R + T ≈ 1** (the green line), which shows that the lossless simulation conserves energy.

Above about 2.4 GHz the curves break down, and R + T rises well above 1 near 8–9 GHz. This is not physical. The grid is too coarse there (see §5), and the source carries very little energy at those frequencies, so dividing by the source spectrum amplifies numerical noise.

### 4.2 2-D field distribution

![2-D Ex field surface](Results2.jpg)

*Figure 2. Surface plot of Ex over the 67 × 110 grid.*

The surface shows a striped, periodic Ex pattern along z: a plane wave travelling down the parallel-plate region. Along z the field alternates between higher and lower values, which is the expected interference pattern between the forward wave and waves reflected inside the domain.

### 4.3 Validation against the analytical solution

To check accuracy, the 1-D model was reproduced with the same grid, source and boundaries. Its output was compared with the exact transmittance of a lossless dielectric slab:

$$T = \left|\frac{(1-r^2)\,e^{-j\delta}}{1 - r^2 e^{-2j\delta}}\right|^2,\qquad r = \frac{1-n}{1+n},\quad \delta = \frac{2\pi f\, n\, d}{c_0}$$

![FDTD vs analytical](images/validation_fdtd_vs_analytical.png)

*Figure 3. Top: FDTD R, T and R + T from 0 to 2.5 GHz. Bottom: FDTD transmittance (red) compared with the analytical Fabry–Pérot result (dashed).*

#### Key numerical results

| Quantity | Theory | FDTD |
|---|---|---|
| Single-interface reflectance ((n−1)/(n+1))² | 0.3047 | — |
| Maximum slab reflectance 4r²/(1+r²)² | 0.7160 | 0.726 (0 – 0.5 GHz) |
| Minimum slab transmittance 1 − R_max | 0.2840 | 0.279 (0 – 0.5 GHz) |
| Resonance spacing c₀ / (2 n d) | 141.97 MHz | 142.1 MHz (first peak) |
| Peak transmittance at resonance | 1.000 | 0.99 – 1.00 (below 1 GHz) |

#### Transmission resonance frequencies

| Order m | Analytical f_m (MHz) | FDTD (MHz) | Error |
|---|---|---|---|
| 1 | 142.0 | 142.1 | +0.08 % |
| 2 | 283.9 | 282.9 | −0.36 % |
| 3 | 425.9 | 424.2 | −0.41 % |
| 4 | 567.9 | 562.5 | −0.94 % |
| 5 | 709.8 | 700.4 | −1.33 % |
| 6 | 851.8 | 834.6 | −2.02 % |
| 7 | 993.8 | 966.7 | −2.73 % |
| 8 | 1135.7 | 1095.8 | −3.51 % |
| 10 | 1419.7 | 1342.5 | −5.44 % |
| 12 | 1703.6 | 1571.2 | −7.77 % |
| 14 | 1987.5 | 1777.9 | −10.55 % |

#### Energy conservation |R + T − 1|

| Band | Mean error | Max error |
|---|---|---|
| 0 – 0.5 GHz | 0.29 % | 0.89 % |
| 0 – 1.0 GHz | 0.32 % | 1.36 % |
| 0 – 1.5 GHz | 0.68 % | 4.05 % |
| 0 – 2.0 GHz | 1.54 % | 23.9 % |

#### Sample spectrum values (FDTD vs analytical)

| f (GHz) | R (FDTD) | T (FDTD) | R + T | R (exact) | T (exact) |
|---|---|---|---|---|---|
| 0.10 | 0.6186 | 0.3833 | 1.0019 | 0.6178 | 0.3822 |
| 0.25 | 0.5365 | 0.4628 | 0.9993 | 0.5399 | 0.4601 |
| 0.50 | 0.7196 | 0.2793 | 0.9989 | 0.7150 | 0.2850 |

**Interpretation.** Below about 0.6 GHz the FDTD results match the exact solution to within 1 %. At higher frequencies the resonances drift progressively lower than theory, by −10.6 % at 2 GHz. This is **numerical dispersion**: on a discrete grid, the simulated wave travels slower than the real one when there are too few cells per wavelength.

| Frequency | Cells per wavelength inside slab |
|---|---|
| 0.5 GHz | 15.3 |
| 1.0 GHz | 7.7 |
| 2.0 GHz | 3.8 |
| 2.4 GHz | 3.2 |

A common rule of thumb is at least 10–20 cells per wavelength **inside the densest material**.

---

## 5. Observations and Possible Improvements

These points come from reading `Model.m` and are useful if you extend the code:

1. **Grid resolution.** `lambda = c0/fmax*nmax` multiplies by the refractive index instead of dividing. Also, `nmax = 1.86` is lower than the slab's actual index (√12 ≈ 3.46). Using `lambda = c0/fmax/sqrt(er)` would refine the grid and remove most of the high-frequency error shown above.
2. **Slab drawing.** `nz1` is reassigned to 4 (for the 2-D model) before the animation loop runs. As a result, the green rectangle in the 1-D animation is drawn in the wrong place, although the simulated slab itself is correct.
3. **2-D source width.** `F = exp(-(t-t0)^2/T^2)` uses `T`, which by that point holds the loop counter from the 1-D loop (2,078) rather than a time width. The source therefore stays almost constant at 1, which is why Figure 2 is a flat surface near 1.
4. **2-D excitation is uniform in x.** As a result Ez stays zero and the PEC strips have no effect; the model behaves like a 1-D plane wave. Placing a point or localised source would excite the strips.
5. **Frequency sweep.** The loop over 700 MHz – 10 GHz has an empty body, so it re-plots the same spectrum for every frequency.
6. **Performance.** The Fourier transform loops over 24,001 frequencies on every time step, and `K(nf)^T` is recomputed each time. Vectorising this (e.g. `REF = REF + (K.^T)*Ey(1)`) and plotting less often would make it much faster.

---

## 6. How to Run

1. Open MATLAB (tested with R2024b) and set the repository folder as the working directory.
2. Run:
   ```matlab
   Model
   ```
3. Expected outputs:
   - **Figure 1:** a live animation of Ey (blue) and Hx (red) passing through the slab.
   - **Figure 2:** the reflectance / transmittance / energy conservation spectrum.
   - **2-D mesh:** the animated Ex field over 4,501 steps.

> The 1-D run performs 2,078 iterations × 24,001 frequency points, and the 2-D run animates 4,501 frames. Expect several minutes of run time.

---

## 7. Conclusion

The FDTD method reproduces the physics of wave–slab interaction:

- clear Fabry–Pérot transmission resonances spaced c₀/(2nd) ≈ 142 MHz apart;
- a maximum reflectance of about 0.72, in line with theory;
- energy conservation (R + T = 1) to within 1 % in the well-resolved band.

Agreement with the analytical solution gets worse as the number of cells per wavelength falls, which shows that grid resolution in high-index materials governs FDTD accuracy.

The full write-up, including the derivations and discussion, is in [FDTD Program.docx](FDTD%20Program.docx).

## License

See [LICENSE](LICENSE).
