"""
ThoriumSim - Parametric Material Builder
Supports:
  1. 'thorium' - Solid PWR ThO2-UO2 pin
  2. 'uo2' - Solid PWR UO2 baseline pin
  3. 'msr_thorium' - Liquid FLiBe-ThF4-UF4 molten salt channel with graphite moderator
"""

import openmc


def build_materials(cfg_materials: dict, fuel_type: str = "thorium"):
    """
    Builds OpenMC materials from YAML specifications.
    Returns (openmc.Materials, dict[str, openmc.Material]) keyed by role
    ('fuel', 'moderator', and for solid pins 'gap', 'clad').
    """
    materials = openmc.Materials()
    mat_map: dict[str, openmc.Material] = {}
    fuel_cfg = cfg_materials.get("fuel", {})

    # =========================================================================
    # 1. Molten Salt Reactor (MSR) Fuel & Moderator
    # =========================================================================
    if fuel_type.lower() == "msr_thorium":
        # Liquid FLiBe-Th-U salt: LiF (71.7) - BeF2 (16.0) - ThF4 (10.5) - UF4 (1.8 mol%)
        salt_density = fuel_cfg.get("density", 3.35)
        fuel = openmc.Material(name="FLiBe_Thorium_Salt")
        fuel.set_density("g/cm3", salt_density)

        lif_mol = fuel_cfg.get("lif_mol_fraction", 0.717)
        bef2_mol = fuel_cfg.get("bef2_mol_fraction", 0.160)
        thf4_mol = fuel_cfg.get("thf4_mol_fraction", 0.105)
        uf4_mol = fuel_cfg.get("uf4_mol_fraction", 0.018)
        enrichment = fuel_cfg.get("u235_enrichment", 0.1975)

        # Lithium: 99.995% Li-7 to prevent Tritium production from Li-6
        fuel.add_nuclide("Li7", lif_mol * 0.99995, "ao")
        fuel.add_nuclide("Li6", lif_mol * 0.00005, "ao")
        fuel.add_nuclide("Be9", bef2_mol, "ao")
        fuel.add_nuclide("Th232", thf4_mol, "ao")
        fuel.add_nuclide("U235", uf4_mol * enrichment, "ao")
        fuel.add_nuclide("U238", uf4_mol * (1.0 - enrichment), "ao")

        # Fluorine balance
        f_total = lif_mol * 1.0 + bef2_mol * 2.0 + thf4_mol * 4.0 + uf4_mol * 4.0
        fuel.add_nuclide("F19", f_total, "ao")
        fuel.depletable = True
        materials.append(fuel)
        mat_map["fuel"] = fuel

        # Nuclear Graphite Moderator
        mod_cfg = cfg_materials.get("moderator", {})
        graphite = openmc.Material(name="Nuclear_Graphite")
        graphite.set_density("g/cm3", mod_cfg.get("density", 1.84))
        graphite.add_nuclide("C0", 1.0, "ao")
        graphite.add_s_alpha_beta("c_Graphite")
        materials.append(graphite)
        mat_map["moderator"] = graphite

        return materials, mat_map

    # =========================================================================
    # 2. Solid Fuel Pin-Cells (PWR Thorium & UO2)
    # =========================================================================
    fuel_density = fuel_cfg.get("density", 9.50)

    if fuel_type.lower() == "thorium":
        fuel = openmc.Material(name="ThO2_UO2_Fuel")
        fuel.set_density("g/cm3", fuel_density)

        tho2_wt = fuel_cfg.get("tho2_wt_fraction", 0.75)
        uo2_wt = fuel_cfg.get("uo2_wt_fraction", 0.25)
        enrichment = fuel_cfg.get("u235_enrichment", 0.195)

        u_molar_mass = enrichment * 235.0439 + (1.0 - enrichment) * 238.0508
        th_molar_mass = 232.0381
        o_molar_mass = 15.9994

        th_metal_wt = tho2_wt * (th_molar_mass / (th_molar_mass + 2.0 * o_molar_mass))
        u_metal_wt = uo2_wt * (u_molar_mass / (u_molar_mass + 2.0 * o_molar_mass))

        fuel.add_nuclide("Th232", th_metal_wt, "wo")
        fuel.add_nuclide("U235", u_metal_wt * enrichment, "wo")
        fuel.add_nuclide("U238", u_metal_wt * (1.0 - enrichment), "wo")
        fuel.add_nuclide("O16", 1.0 - (th_metal_wt + u_metal_wt), "wo")

    elif fuel_type.lower() == "uo2":
        fuel = openmc.Material(name="UO2_Fuel")
        fuel.set_density("g/cm3", fuel_density)

        enrichment = fuel_cfg.get("u235_enrichment", 0.045)
        u_molar_mass = enrichment * 235.0439 + (1.0 - enrichment) * 238.0508
        o_molar_mass = 15.9994
        u_metal_wt = u_molar_mass / (u_molar_mass + 2.0 * o_molar_mass)
        fuel.add_nuclide("U235", u_metal_wt * enrichment, "wo")
        fuel.add_nuclide("U238", u_metal_wt * (1.0 - enrichment), "wo")
        fuel.add_nuclide("O16", 1.0 - u_metal_wt, "wo")
    else:
        raise ValueError(f"Unsupported fuel_type: {fuel_type}")

    fuel.depletable = True
    materials.append(fuel)
    mat_map["fuel"] = fuel

    # Gas Gap
    gap_cfg = cfg_materials.get("gap", {})
    gap = openmc.Material(name="Helium_Gap")
    gap.set_density("g/cm3", gap_cfg.get("density", 0.001598))
    gap.add_nuclide("He4", 1.0, "ao")
    materials.append(gap)
    mat_map["gap"] = gap

    # Cladding (Zircaloy-4: Zr balance, 1.45 wt% Sn, 0.21 wt% Fe, 0.10 wt% Cr)
    clad_cfg = cfg_materials.get("clad", {})
    clad = openmc.Material(name="Zircaloy-4")
    clad.set_density("g/cm3", clad_cfg.get("density", 6.56))
    clad.add_element("Zr", 0.9824, "wo")
    clad.add_element("Sn", 0.0145, "wo")
    clad.add_element("Fe", 0.0021, "wo")
    clad.add_element("Cr", 0.0010, "wo")
    materials.append(clad)
    mat_map["clad"] = clad

    # Moderator (Borated Water)
    mod_cfg = cfg_materials.get("moderator", {})
    water = openmc.Material(name="Borated_Water")
    water.set_density("g/cm3", mod_cfg.get("density", 0.712))

    boron_ppm = mod_cfg.get("boron_ppm", 600.0)
    b_ratio = (boron_ppm * 1e-6) * (18.015 / 10.811)

    water.add_nuclide("H1", 2.0, "ao")
    water.add_nuclide("O16", 1.0, "ao")
    water.add_nuclide("B10", b_ratio * 0.199, "ao")
    water.add_nuclide("B11", b_ratio * 0.801, "ao")
    water.add_s_alpha_beta("c_H_in_H2O")
    materials.append(water)
    mat_map["moderator"] = water

    return materials, mat_map
