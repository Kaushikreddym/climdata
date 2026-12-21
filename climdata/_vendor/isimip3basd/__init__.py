"""
ISIMIP3BASD - Bias Adjustment and Statistical Downscaling

Vendored and modified from ISIMIP3BASD v2.5.0, https://doi.org/10.5281/zenodo.2549631
Licence: AGPL-3.0-or-later (see LICENSE.txt); changes are listed in README.md.
Reference: Lange (2019) https://doi.org/10.5194/gmd-12-3055-2019

This is a vendored copy of the ISIMIP3BASD code for bias adjustment
and statistical downscaling of climate model data.
"""

from . import bias_adjustment
from . import statistical_downscaling
from . import utility_functions

__all__ = ['bias_adjustment', 'statistical_downscaling', 'utility_functions']
