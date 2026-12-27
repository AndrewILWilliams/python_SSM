# How the model uses Meador and Weaver (1980)

> Meador, W. E., and W. R. Weaver, 1980: Two-stream approximations to radiative transfer in planetary atmospheres: A unified description of existing methods and a new improvement. *J. Atmos. Sci.*, **37**, 630–643. [Journal page](https://doi.org/10.1175/1520-0469(1980)037%3C0630:TSATRT%3E2.0.CO;2) · [PDF](papers/Meador_Weaver_1980.pdf)

**In short:** the paper gives the exact reflectance and transmittance of one uniform layer, in a form that works for any two-stream method. The shortwave solver uses those formulas for every layer. It takes the *solutions* from the paper, but not the paper's own new method for choosing the coefficients.

All of this is in one function, `two_stream_layer` in [`python_SSM/shortwave.py`](../python_SSM/shortwave.py).

## What the paper shows

Two-stream methods replace the full angular distribution of light with two numbers, the upward and downward flux. Many versions existed, each with its own derivation. The paper shows that they all solve the same pair of equations (their Eqs. 12 and 13):

```math
\frac{dI^+}{d\tau}=\gamma_1I^+-\gamma_2I^--\pi F\omega_0\gamma_3e^{-\tau/\mu_0}
```

```math
\frac{dI^-}{d\tau}=\gamma_2I^+-\gamma_1I^-+\pi F\omega_0\gamma_4e^{-\tau/\mu_0}
```

The methods differ only in the coefficients $\gamma_1$ to $\gamma_4$. So the equations need solving only once, and changing method means changing the coefficients and nothing else.

What each coefficient does:

- $\gamma_1$: how fast a diffuse stream loses light, by absorption or by being turned around
- $\gamma_2$: how fast light is turned around into the opposite stream
- $\gamma_3$, $\gamma_4$: the shares of scattered direct sunlight that go up and down

## Notation

| Paper | Here | Code | Meaning |
|---|---|---|---|
| $I^+$, $I^-$ | $F^\uparrow$, $F^\downarrow$ | `up`, `diffuse` | upward and downward diffuse flux |
| $\pi F$ | $S$ | `S` | direct solar flux, normal to the beam |
| $\tau'$ | $\tau$ | `tau` | optical thickness of the layer |
| $\omega_0$ | $\omega$ | `ssa` | single-scattering albedo |
| $g$ | $g$ | `g` | asymmetry factor |
| $k$ | $\lambda$ | `lam` | decay rate of diffuse light, $\sqrt{\gamma_1^2-\gamma_2^2}$ |
| $\alpha_1$, $\alpha_2$ | same | `a1`, `a2` | combinations of the four coefficients |

Careful: the paper writes $\tau'$ for a layer's total optical thickness. Elsewhere in this repository, a prime means "after delta-Eddington scaling".

## Which result is used where

| Paper | Gives | In `two_stream_layer` |
|---|---|---|
| Eqs. 12, 13 | the equations being solved | not computed; everything below is their solution |
| Eqs. 16, 17, 18 | $\alpha_1$, $\alpha_2$, $k$ | `a1`, `a2`, `lam` |
| Eq. 21 | $\gamma_3+\gamma_4=1$, conservation of energy | `g4 = 1 - g3` |
| Eq. 14 | albedo $R$ for direct sunlight | `R0` $=\mu_0R$ |
| Eq. 15 | transmittance $T$ for direct sunlight | `T0` $=\mu_0\left(T-e^{-\tau/\mu_0}\right)$ |
| Eq. 25 | reflectance $R'$ | `R` |
| Eq. 26 | transmittance $T'$ | `T` |
| Table 1 | coefficients of seven methods | only $\gamma_3$, from the Eddington row; see below |

### Direct sunlight: Eqs. 14 and 15

These are for a layer lit only by the sun, with no diffuse light coming in from above or below. Two conversions are needed:

- The paper divides by the flux through a *horizontal* surface, $\mu_0\pi F$. The code works per unit flux *normal to the beam*, which gives the factor $\mu_0$.
- The paper's $T$ includes sunlight that passes straight through. The code tracks that separately, as `t0`, so it is subtracted.

### Diffuse light: Eqs. 25 and 26

Inside a cloudy column each layer is also lit by diffuse light from its neighbours. That needs the solution of the same equations with the solar term removed.

The paper derives Eqs. 25 and 26 for a different purpose. There they describe methods that treat *all* light as diffuse, sunlight included. The mathematics is the same: light enters at one face, with no source inside. We use the formulas for the light that really is diffuse, and Eqs. 14 and 15 for the direct beam.

A uniform layer looks the same from both sides, so one `R` and one `T` serve for light from above and from below.

### The same formulas, rearranged for accuracy

The code does not type in Eqs. 14 and 15 as printed, because computers handle that form badly in three cases:

| Problem | What the code does |
|---|---|
| $e^{+k\tau}$ overflows in thick clouds | multiplies top and bottom by $e^{-k\tau}$, so only decaying exponentials remain |
| Thin layers subtract nearly equal numbers | writes the formulas in terms of $1-e^{-x}$, computed with `expm1` |
| $k\mu_0=1$ gives 0/0, though the true answer is finite | moves $\mu_0$ by one part in a million when it is that close |

With no absorption, $k=0$. The code uses a tiny $k$ instead of switching to the paper's special formulas, Eqs. 24 and 29, and agrees with them.

## Which coefficients, and why they are not in the paper

The model uses the *practical improved flux method* (PIFM; Zdunkowski et al. 1980). RTE makes the same choice, with the same Meador and Weaver layer solution (Pincus et al. 2019, Sect. 2.2):

```math
\gamma_1=\tfrac14\left[8-\omega(5+3g)\right],\qquad\gamma_2=\tfrac34\,\omega(1-g),\qquad\gamma_3=\tfrac14(2-3g\mu_0)
```

PIFM is not one of the seven methods in Table 1, but it is a close relative of the first, the Eddington approximation. $\gamma_3$ is the same, and the other two differ by the same small amount:

```math
\gamma_1^\mathrm{PIFM}=\gamma_1^\mathrm{Edd}+\tfrac14(1-\omega),\qquad\gamma_2^\mathrm{PIFM}=\gamma_2^\mathrm{Edd}+\tfrac14(1-\omega)
```

- **With no absorption** ($\omega=1$) the two methods are identical. Cloud droplets and air molecules are close to this limit.
- **With absorption,** PIFM avoids an oddity that the paper points out in its closing discussion. The Eddington $\gamma_2$ becomes negative for small $\omega$, and light can be "turned around" without any scattering. In PIFM, $\gamma_2$ is proportional to $\omega$, so gas that only absorbs reflects nothing.

PIFM also meets the paper's two requirements for any two-stream method: $\gamma_3+\gamma_4=1$ (Eq. 21), and $\gamma_1=\gamma_2$ when $\omega=1$ (Eq. 23).

The paper's own new method, the "hybrid modified Eddington-delta function" in the last row of Table 1, is **not** used. To try it, or any other row, replace `g1`, `g2` and `g3` in `two_stream_layer`. Everything after those lines stays the same, which is the point of the paper.

## Why the clouds are delta-scaled first

The paper shows that the Eddington $\gamma_3$ goes wrong for strong forward scattering. When $g>2/(3\mu_0)$ it is negative, and so is the albedo of a thin layer. Cloud droplets have $g=0.85$, so this happens whenever the sun is high ($\mu_0>0.78$).

The paper's remedy is to evaluate $\gamma_3$ from the full phase function. This model uses a different one, delta-Eddington scaling (Joseph et al. 1976). It treats the forward peak as light that was not scattered, which changes the asymmetry to

```math
g'=\frac{g}{1+g}\le\frac12
```

With $g'$ at most ½, $\gamma_3$ is always positive.

The scaling acts only through the direct beam. It leaves both $\tau(1-\omega)$ and $\tau\omega(1-g)$ unchanged, and the diffuse $R$ and $T$ depend on nothing else, so they are the same with or without it. Petty (2006, Sect. 13.6 and App. A.2) discusses this kind of similarity between layers, and the reasons for scaling.

The figure tests this on the cases of the paper's Figs. 1 and 5. The grey curves are an accurate calculation with 48 angles per hemisphere, made for this page. The code never lets a layer reflect less than nothing, so the unscaled curve stops at zero where the formula would go negative.

![Albedo of a single layer against solar angle](two_stream_albedo.png)

- **High sun** (right side of each panel): scaling helps, most clearly for thin and medium layers.
- **Low sun** (left side): both versions reflect too little when the sun is near the horizon, and for thin layers scaling makes that worse. This is a limit of two streams, to keep in mind near sunrise and sunset.

`python scripts/plot_two_stream.py` remakes the figure.

## What the paper does not cover

It solves one uniform layer over a black surface. Combining layers with different properties, over a reflecting surface, is done by the adding method of Shonk and Hogan (2008) in `solve_shortwave`; see [equations.md](equations.md#stacking-the-layers).

## Checks

[`tests/test_meador_weaver.py`](../tests/test_meador_weaver.py) compares the code with the paper's formulas as printed:

- Eqs. 14, 15, 25 and 26 for about 20,000 random layers, agreeing to 10⁻⁹ or better
- Eqs. 24 and 29, the limits with no absorption
- the relation between PIFM and Eddington, and the sign of $\gamma_3$ after scaling
- that delta scaling leaves the diffuse $R$ and $T$ unchanged

## Other references

- Joseph, J. H., W. J. Wiscombe, and J. A. Weinman, 1976: The delta-Eddington approximation for radiative flux transfer. *J. Atmos. Sci.*, **33**, 2452–2459.
- Petty, G. W., 2006: *A First Course in Atmospheric Radiation*. 2nd ed. Sundog Publishing, Madison, Wisconsin. Chapter 13 is a gentler introduction to two-stream methods, though it leaves out the direct solar beam.
- Pincus, R., E. J. Mlawer, and J. S. Delamere, 2019: Balancing accuracy, efficiency, and flexibility in radiation calculations for dynamical models. *J. Adv. Model. Earth Syst.*, **11**, 3074–3089, [doi:10.1029/2019MS001621](https://doi.org/10.1029/2019MS001621), [PDF](papers/Pincus_et_al_2019.pdf).
- Shonk, J. K. P., and R. J. Hogan, 2008: Tripleclouds: An efficient method for representing horizontal cloud inhomogeneity in 1D radiation schemes by using three regions at each height. *J. Climate*, **21**, 2352–2370, [doi:10.1175/2007JCLI1940.1](https://doi.org/10.1175/2007JCLI1940.1), [PDF](papers/Shonk_Hogan_2008.pdf).
- Zdunkowski, W. G., R. M. Welch, and G. Korb, 1980: An investigation of the structure of typical two-stream methods for the calculation of solar fluxes and heating rates in clouds. *Contrib. Atmos. Phys.*, **53**, 147–166.
