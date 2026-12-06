"""SnowDRIP: a steady-state temperature-index model with firn refreezing for glaciers."""

__version__ = "1.0.0.dev0"

from .melt import DAYS_IN_MONTH, degree_days, melt_daily, surface_forcing
from .model import T_RANGE, ela_elevation, ela_offset, net_balance, run
from .params import (CP, DDF_ICE, DDF_SNOW, ICE_MEASURED_FORCING, LF, RHO_IMP, RHO_I, RHO_SNOW, RHO_WATER, SEC_PER_YEAR, Params,
                     degree_day_params, measured_forcing_params)
from .refreeze import (W_TOL, ablation_column_density, deep_share, equivalent_burial, firn,
                       irreducible_water, refrozen_share, shallow_depth, skin_depth, snow_conductivity, temperate_weight)
