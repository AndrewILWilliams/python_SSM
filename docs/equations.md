# Equations and where they live

The model runs through these steps in order. Layers are numbered from the top. Wavenumber $\nu$ is in cm⁻¹ and everything else is in SI units.

For background, see Petty (2006), an introductory textbook. The sections that match this model are cited below.

## 1. Absorption coefficients · `spectroscopy.py`

| Process | Formula | Function |
|---|---|---|
| Lines | $\kappa(\nu)=\sum_i\kappa_ie^{-\lvert\nu-\nu_i\rvert/l_i}$ | `exponentials` |
| H₂O continuum | 0.004 m² kg⁻¹ below 1700 cm⁻¹, 0.0002 above | `continuum` |
| Rayleigh scattering | $\frac{g_0}{p_0}0.008569\lambda^{-4}(1+0.0113\lambda^{-2}+0.00013\lambda^{-4})$, $\lambda$ in µm | `rayleigh` |

Here $g_0$ is gravity and $p_0=1013.25$ hPa. All parameters are fields of the `Spectroscopy` class, with their sources in comments.

## 2. Absorber amounts · `absorber_paths` in `atmosphere.py`

The mass of air in a layer is $\Delta p/g_0$, and the mass of each gas is $m_i=x_i(M_i/M_\mathrm{air})\Delta p/g_0$, where $x_i$ is its mole fraction. These are scaled for conditions away from the reference:

```math
u_\mathrm{lines}=m\,\frac{p}{p_\mathrm{ref}},\qquad u_\mathrm{cnt}=m_\mathrm{H_2O}\,\frac{e}{e^*(T_\mathrm{ref})}\,e^{\sigma(T_\mathrm{ref}-T)}
```

with $p_\mathrm{ref}=500$ hPa, $T_\mathrm{ref}=260$ K and $\sigma=0.02$ K⁻¹. A layer's optical depth is the sum of $\kappa u$ over the absorbers.

Why these scalings:

- **Lines:** collisions with air broaden absorption lines in proportion to pressure. A strong line is already opaque at its centre, so extra absorption comes from its wings, and it grows as $\sqrt{p\,m}$ (Petty 2006, Eqs. 9.35 and 10.33). Pressure and absorber mass therefore count equally, as they do in $u_\mathrm{lines}$.
- **Continuum:** the absorption per unit volume goes roughly as the square of the water vapour density (Petty 2006, p. 270). One factor is the mass $m_\mathrm{H_2O}$ and the other is the vapour pressure $e$.

## 3. Wavenumber grid · `grid.py`

Interval edges are placed at equal steps of

```math
\int_{\nu_\mathrm{min}}^{\nu}\left|\frac{d\ln\tau_\mathrm{ref}}{d\nu'}\right|d\nu'
```

so that spacing is inversely proportional to the slope of $\ln\tau_\mathrm{ref}$, the optical depth of a reference column (`optical_depth_grid`). `uniform_grid` gives equal widths. Absorption is evaluated at interval centres, and the Planck function is integrated over each interval (`SpectralGrid.planck_fractions`).

## 4. Longwave · `solve_longwave` in `longwave.py`

$B$ is the Planck flux in an interval. With $x=D\Delta\tau$, $D=1.64$ and $t=e^{-x}$, for a layer with top $k$ and base $k+1$:

```math
F^\downarrow_{k+1}=t\,F^\downarrow_k+(1-t)B_{k+1}+\Phi\,(B_\mathrm{mid}-B_{k+1})
```

```math
F^\uparrow_k=t\,F^\uparrow_{k+1}+(1-t)B_k+\Phi\,(B_\mathrm{mid}-B_k),\qquad\Phi=2\left(\frac{1-t}{x}-t\right)
```

$D$ is the diffusivity factor. It replaces an integral over all slant paths with a single angle (Petty 2006, Sect. 8.2.2, who uses 5/3). A single fixed angle and a source linear in optical depth are also RTE's usual choices for the longwave without scattering (Pincus et al. 2019, Sects. 2.2 and 3; [PDF](papers/Pincus_et_al_2019.pdf)).

At the top $F^\downarrow=0$. At the surface $F^\uparrow=\varepsilon B(T_\mathrm{sfc})+(1-\varepsilon)F^\downarrow$. For very thin layers `phi` uses the series $2x(\tfrac12-\tfrac x3)$.

## 5. Shortwave · `shortwave.py`

**Delta-Eddington scaling** (`delta_scale`), for cloud only, with $f=g^2$:

```math
\tau'=(1-\omega f)\tau,\qquad\omega'=\frac{(1-f)\omega}{1-\omega f},\qquad g'=\frac{g-f}{1-f}
```

**Mixing gas, air and cloud** (`SSM.sw_optics`): optical depths add, $\omega$ is the total scattering optical depth over the total, and $g$ is weighted by scattering.

**One layer** (`two_stream_layer`): the exact solution from Meador and Weaver (1980), explained in [its own page](meador_weaver_1980.md). It returns five numbers:

| Symbol | Code | Meaning |
|---|---|---|
| $R$, $T$ | `R`, `T` | fraction of diffuse light reflected and transmitted |
| $R^0$, $T^0$ | `R0`, `T0` | direct beam scattered up and down, per unit flux normal to the beam |
| $t^0=e^{-\tau/\mu_0}$ | `t0` | fraction of the direct beam that passes straight through |

### Stacking the layers

This is the adding method (`solve_shortwave`). The layers light each other, so all the fluxes depend on one another. Two sweeps through the column solve for them exactly. These are Eqs. 8–12 of Shonk and Hogan (2008, Sect. 3a; [PDF](papers/Shonk_Hogan_2008.pdf)). RTE works the same way: it finds each layer's reflectance and transmittance from Meador and Weaver (1980), then combines the layers with Shonk and Hogan's equations (Pincus et al. 2019, Sect. 2.2; [PDF](papers/Pincus_et_al_2019.pdf)).

| Here | Code | Shonk and Hogan | Meaning |
|---|---|---|---|
| $A_k$ | `A` | $\alpha$ | albedo of everything below level $k$ |
| $Q_k$ | `Q` | $G$ | diffuse light sent up from below level $k$ that began as direct sunlight |
| $\beta_k$ | `beta` | $\beta$ | sum of all the bounces between layer $k$ and what lies below |
| $R^0_kS_k$, $T^0_kS_k$ | `R0 * S`, `T0 * S` | $S^+$, $S^-$ | direct sunlight that layer $k$ scatters up and down |

**First, the direct beam.** It only gets weaker on the way down: $S_{k+1}=t^0_kS_k$.

**Sweep up from the surface.** Treat everything below a level as a single surface, with albedo $A$, that also sends up light $Q$ of its own. The ground, with albedo $\alpha_\mathrm{sfc}$, has $A=\alpha_\mathrm{sfc}$ and $Q=\alpha_\mathrm{sfc}\mu_0S$. Now put layer $k$ on top. Diffuse light arriving from above is reflected by the layer, or passes through it, reflects from below and passes back out, after any number of bounces in between (their Eq. 8):

```math
A_k=R_k+T_k^2A_{k+1}\left[1+R_kA_{k+1}+(R_kA_{k+1})^2+\dots\right]
```

The series has a simple sum (their Eqs. 9 and 10):

```math
A_k=R_k+T_k^2A_{k+1}\beta_k,\qquad\beta_k=\frac{1}{1-A_{k+1}R_k}
```

The light sent up is what the layer scatters up itself, plus what comes from below and gets through (their Eq. 11):

```math
Q_k=R^0_kS_k+T_k\beta_k\left(Q_{k+1}+A_{k+1}T^0_kS_k\right)
```

**Sweep down from the top,** where $F^\downarrow=0$. Knowing $A$ and $Q$ at every level, each layer gives the diffuse fluxes at its base:

```math
F^\downarrow_{k+1}=\beta_k\left(T_kF^\downarrow_k+R_kQ_{k+1}+T^0_kS_k\right),\qquad F^\uparrow_k=A_kF^\downarrow_k+Q_k
```

The second of these is their Eq. 12. They solve for the upward flux first (Eq. 13), which is equivalent.

Petty (2006, Sects. 13.7 and 13.8) gives a gentler derivation for diffuse light only.

The main subject of Shonk and Hogan's paper, splitting each layer into clear sky, thin cloud and thick cloud ("Tripleclouds"), is **not** used here. This model solves one clear and one overcast column and averages them, as described in section 6.

The total downward flux adds the direct beam, $\mu_0S_k$.

## 6. Cloud cover and heating · `model.py`

A cloud's optical depth is its water path times a fixed extinction, 100 m² kg⁻¹ in the shortwave. For droplets much larger than the wavelength, $\tau=3L/(2\rho_wr)$, where $L$ is the water path, $\rho_w$ the density of water and $r$ the droplet radius (Petty 2006, Eq. 7.74). So the default corresponds to $r=15$ µm. Smaller droplets give a larger extinction: 150 m² kg⁻¹ for 10 µm.

With cloud fraction $c$, fluxes are $(1-c)F_\mathrm{clear}+cF_\mathrm{overcast}$. The heating rate of a layer comes from the net downward flux at its top and base (`heating_rate`):

```math
\frac{dT}{dt}=\frac{g_0}{c_p}\,\frac{F^\mathrm{net}_\mathrm{top}-F^\mathrm{net}_\mathrm{base}}{\Delta p}
```

In the longwave, this heating can be split into exchanges of radiation with the surface, with space, and with the air above and below (Petty 2006, Eq. 10.65). Exchanges between layers are often small, because nearby layers have similar temperatures and the contributions from above and below partly cancel. Emission to space has nothing coming back, so it is often the largest term. This is the *cooling-to-space* approximation. The model does not use it, but it helps to explain the cooling rates that the model gives.

## References

- Meador, W. E., and W. R. Weaver, 1980: Two-stream approximations to radiative transfer in planetary atmospheres: A unified description of existing methods and a new improvement. *J. Atmos. Sci.*, **37**, 630–643, [PDF](papers/Meador_Weaver_1980.pdf).
- Petty, G. W., 2006: *A First Course in Atmospheric Radiation*. 2nd ed. Sundog Publishing, Madison, Wisconsin.
- Pincus, R., E. J. Mlawer, and J. S. Delamere, 2019: Balancing accuracy, efficiency, and flexibility in radiation calculations for dynamical models. *J. Adv. Model. Earth Syst.*, **11**, 3074–3089, [doi:10.1029/2019MS001621](https://doi.org/10.1029/2019MS001621), [PDF](papers/Pincus_et_al_2019.pdf).
- Shonk, J. K. P., and R. J. Hogan, 2008: Tripleclouds: An efficient method for representing horizontal cloud inhomogeneity in 1D radiation schemes by using three regions at each height. *J. Climate*, **21**, 2352–2370, [doi:10.1175/2007JCLI1940.1](https://doi.org/10.1175/2007JCLI1940.1), [PDF](papers/Shonk_Hogan_2008.pdf).
