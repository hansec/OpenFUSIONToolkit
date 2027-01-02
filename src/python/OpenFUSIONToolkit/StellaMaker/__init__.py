#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
'''! Python interface for StellaMaker 3D MHD equilibrium functionality

@authors Chris Hansen
@date January 2027
@ingroup doxy_oft_python
'''
from ._core import StellaMaker, stella_settings, StellaMaker_field_interpolator

__all__ = ["StellaMaker", "stella_settings", "StellaMaker_field_interpolator"]
