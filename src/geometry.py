"""
ThoriumSim - Parametric Geometry Builder
Supports:
  1. Solid PWR Pin-Cell (Pellet, gap, clad in square water lattice)
  2. Molten Salt Channel (Liquid fuel salt channel in graphite moderator block)
"""

import math
import openmc


def build_geometry(cfg_geom: dict, mat_map: dict[str, openmc.Material], fuel_type: str = "thorium"):
    """
    Constructs a 2D infinite square lattice geometry with reflective boundaries.
    """
    # =========================================================================
    # 1. Molten Salt Reactor (MSR) Channel Geometry
    # =========================================================================
    if fuel_type.lower() == "msr_thorium":
        fuel_salt = mat_map["fuel"]
        graphite = mat_map["moderator"]

        r_channel = cfg_geom.get("channel_radius", 1.0)  # cm
        pitch = cfg_geom.get("pitch", 5.0)              # cm

        c_channel = openmc.ZCylinder(r=r_channel)
        prism = openmc.model.RectangularPrism(
            width=pitch, height=pitch, boundary_type="reflective"
        )

        fuel_cell = openmc.Cell(name="FuelSaltChannel", fill=fuel_salt, region=-c_channel)
        mod_cell = openmc.Cell(name="GraphiteModerator", fill=graphite, region=+c_channel & -prism)

        # Volume definition for depletion power normalization (1 cm axial slice)
        fuel_cell.fill.volume = math.pi * (r_channel**2) * 1.0

        universe = openmc.Universe(cells=[fuel_cell, mod_cell])
        return openmc.Geometry(universe)

    # =========================================================================
    # 2. Solid Fuel Pin-Cell Geometry (PWR)
    # =========================================================================
    fuel_mat = mat_map["fuel"]
    gap_mat = mat_map["gap"]
    clad_mat = mat_map["clad"]
    water_mat = mat_map["moderator"]

    r_pellet = cfg_geom.get("pellet_radius", 0.4096)
    r_gap_out = cfg_geom.get("gap_radius", 0.4178)
    r_clad_out = cfg_geom.get("clad_radius", 0.4750)
    pitch = cfg_geom.get("pitch", 1.2600)

    c_fuel = openmc.ZCylinder(r=r_pellet)
    c_gap = openmc.ZCylinder(r=r_gap_out)
    c_clad = openmc.ZCylinder(r=r_clad_out)

    boundary = openmc.model.RectangularPrism(
        width=pitch, height=pitch, boundary_type="reflective"
    )

    cell_fuel = openmc.Cell(name="FuelPellet", fill=fuel_mat, region=-c_fuel)
    cell_gap = openmc.Cell(name="GasGap", fill=gap_mat, region=+c_fuel & -c_gap)
    cell_clad = openmc.Cell(name="Cladding", fill=clad_mat, region=+c_gap & -c_clad)
    cell_mod = openmc.Cell(name="Moderator", fill=water_mat, region=+c_clad & -boundary)

    cell_fuel.fill.volume = math.pi * (r_pellet**2) * 1.0

    universe = openmc.Universe(cells=[cell_fuel, cell_gap, cell_clad, cell_mod])
    return openmc.Geometry(universe)
