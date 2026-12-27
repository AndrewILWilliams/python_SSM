# Documentation

| Page | What it covers |
|---|---|
| [Using the model](usage.md) | Inputs, outputs, options, and how to change the spectroscopy |
| [Equations and where they live](equations.md) | Every equation in the model, step by step, with the function that computes it |
| [Meador and Weaver (1980)](meador_weaver_1980.md) | How the shortwave solver uses that paper's results, equation by equation ([paper](papers/Meador_Weaver_1980.pdf)) |

## Papers behind the solver

| Paper | What the solver takes from it |
|---|---|
| Meador and Weaver (1980) ([PDF](papers/Meador_Weaver_1980.pdf)) | How much light one layer reflects and transmits: [explanation](meador_weaver_1980.md) |
| Shonk and Hogan (2008) ([PDF](papers/Shonk_Hogan_2008.pdf)) | How to combine the layers, by the adding method: [explanation](equations.md#stacking-the-layers) |
| Pincus et al. (2019) ([PDF](papers/Pincus_et_al_2019.pdf)) | The overall design, which follows RTE: these two methods together in the shortwave, and [one angle with no scattering](equations.md#4-longwave--solve_longwave-in-longwavepy) in the longwave |

For a guided tour with figures, start with the [notebook](../notebooks/python_SSM_demo.ipynb).
