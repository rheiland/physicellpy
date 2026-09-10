"""Generates config/PhysiCell_settings.xml for the pdac_serpin_niche project.

Cell types and their roles here are drawn directly from the Nature paper on
Serpin-expressing PDAC subpopulations (Serpine1/Serpinb2) that remodel the
local ECM (collagen/fibrin deposition), recruit and polarize myeloid cells
through the fibrin-CD11b/CD18 axis, and locally suppress CD8+ T cell
accumulation -- a minority subclone effect ("relatively few cells are
sufficient to suppress CD8+ T cell accumulation within shared spatial
niches"), not a tumor-wide one. See generate_ics.py for how these types are
actually arranged spatially; this script only defines the 9 cell types and
domain -- generic size-class/motility values (not taken from the paper,
which doesn't report cell radii/speeds) are used where cell-biology
literature values are unavailable to me here, and are called out below.

Structure follows user_projects/villagers_zombies/config/PhysiCell_settings.xml
(same skeleton, cell_definition block written programmatically instead of by
hand since 9 types each need every other type listed in their
adhesion/interaction-rate tables).
"""
import os

# name, volume (um^3, -> radius via 4/3 pi r^3), speed (um/min), is_motile
# Volumes/speeds are typical literature size-classes for each cell class
# (small lymphocyte vs. larger epithelial/myeloid/stromal cell, and
# lymphocyte/myeloid crawling speeds vs. near-sessile epithelial/stromal/
# endothelial cells) -- NOT reported in the paper itself.
CELL_TYPES = [
    # (name,                volume,  speed, is_motile, comment)
    ("cancer_serpin_neg",   2494.0,  0.1,   True,  "majority PDAC clone (Serpin-negative / wild-type-like)"),
    ("cancer_serpin_pos",   2494.0,  0.1,   True,  "rare Serpine1/Serpinb2-expressing PDAC subclone -- forms the immunosuppressive niche"),
    ("CD8_Tcell",            494.0,  3.0,   True,  "cytotoxic T cell -- locally excluded near the Serpin+ niche per the paper"),
    ("CD4_Tcell",            494.0,  3.0,   True,  "helper T cell"),
    ("Treg",                 494.0,  2.5,   True,  "regulatory T cell"),
    ("Bcell",                 494.0,  2.0,   True,  "B220+ B cell"),
    ("macrophage",          4849.0,  1.5,   True,  "recruited/polarized near fibrin-rich, Serpin+ niches (CD11b/CD18-fibrin axis)"),
    ("CAF",                 3500.0,  0.1,   True,  "cancer-associated fibroblast -- desmoplastic stroma at the tumor margin"),
    ("endothelial",         1400.0,  0.0,   False, "microvessel-forming cell, sparse in the poorly-vascularized PDAC stroma"),
    # PhysiMeSS fibre type -- name must contain "ecm"/"matrix"/"fiber"/
    # "fibre"/"rod" (PhysiMeSS_fibre.cpp's isFibre(), name-substring match,
    # no separate registration step). Volume/speed are unused for a fibre
    # (PhysiMeSS_Fibre gets its own length/radius from custom_data instead,
    # set below in FIBRE_CUSTOM_DATA, and is immotile) but every
    # CELL_TYPES row still needs values to keep the template uniform.
    ("fibrin_ecm",             1.0,  0.0,   False, "fibrin/collagen ECM -- 'promoting collagen and fibrin deposition' -- "
                                                    "localized and denser around the Serpin+ niche, not tumor-wide"),
]

# custom_data PhysiMeSS_Fibre::assign_fibre_orientation() reads directly
# (see physimess_bindings.cpp / addons/PhysiMeSS/PhysiMeSS_fibre.cpp).
# anisotropic_fibres=0 -> random orientation each fibre, matching a
# disorganized fibrin meshwork rather than an aligned collagen bundle.
FIBRE_CUSTOM_DATA = {
    "fibre_length": 25.0,
    "length_normdist_sd": 5.0,
    "fibre_radius": 1.5,
    "anisotropic_fibres": 0.0,
    "fibre_angle": 0.0,
    "angle_normdist_sd": 0.0,
}

# physimess_update_cell_velocity() (assigned as update_velocity for every
# type here, fibre or not -- see setup_physimess_cell_definition() in
# physimess_bindings.cpp) unconditionally reads
# pCell->custom_data["fibre_stuck_threshold"] as its very first line,
# before even checking isFibre() (PhysiMeSS.cpp:25) -- every real
# PhysiMeSS sample config defines this for every non-fibre cell type
# (confirmed: grep fibre_stuck_threshold across sample_projects/physimess/
# config/*/*.xml, always 0.05). Custom_Cell_Data::operator[] on a name
# that was never registered doesn't throw -- name_to_index_map[name]
# silently inserts a mapping to index 0 (std::unordered_map::operator[]
# default-constructs on a miss), and variables[0] is then an
# out-of-bounds read on any cell type with zero custom_data variables at
# all -- confirmed directly: crashed (SIGSEGV) reproducibly with a single
# lone CD8_Tcell and no fibres anywhere in the simulation. Every type
# needs at least this one variable, or run_simulation_step() segfaults on
# its very first call.
STUCK_THRESHOLD_CUSTOM_DATA = {"fibre_stuck_threshold": 0.05}

DOMAIN_HALF_WIDTH = 350.0  # -> 700 x 700 micron domain, matching the paper's
                            # own spatial-analysis scale (250 micron image
                            # scale bars, 25 micron neighborhood radius) --
                            # a single-niche field of view, not whole-tumor.

# Translates the paper's qualitative spatial findings into PhysiCell
# Hypothesis_Rules. The paper reports correlations (localization patterns),
# not signal/response kinetics, so there's nothing to literally extract --
# these are modeling choices, using "contact with <type>" as the only
# signal available (no diffusible fibrin/PAI substrate is modeled here,
# just the fibrin_ecm agent type and direct cell contacts):
#
#   - macrophage + contact with fibrin_ecm -> migration speed decreases:
#     the fibrin-CD11b/CD18 (Mac-1) axis recruits AND polarizes (retains)
#     macrophages at the niche rather than letting them pass through.
#   - CD8_Tcell + contact with fibrin_ecm -> migration speed decreases:
#     the dense fibrin meshwork physically impedes T cell infiltration.
#   - CD8_Tcell + contact with macrophage -> migration speed increases:
#     baseline cycle_entry is 0 for every type in this model (no
#     proliferation is modeled at all -- see phase_transition_rates in
#     CELL_DEFINITION_TEMPLATE below), so a "decreases cycle entry" rule
#     (the more literal reading of "suppresses accumulation") would be a
#     no-op here. Modeled instead as active repulsion from TAM-dense
#     regions -- reduces local dwell time, the mechanism actually active
#     in this simulation.
#
# max_response/half_max/hill_power are illustrative (same style as
# villagers_zombies's own cell_rules.csv), not paper-derived values.
CELL_RULES = [
    # cell_type,   signal,                   direction,  behavior,          max_response, half_max, hill_power, apply_to_dead
    ("macrophage", "contact with fibrin_ecm", "decreases", "migration speed", 0.1, 1, 4, 0),
    ("CD8_Tcell",  "contact with fibrin_ecm", "decreases", "migration speed", 0.5, 1, 4, 0),
    ("CD8_Tcell",  "contact with macrophage", "increases", "migration speed", 6.0, 1, 4, 0),
]

CELL_DEFINITION_TEMPLATE = """        <cell_definition name="{name}" ID="{id}">
            <phenotype>
                <cycle code="5" name="live">
                    <phase_transition_rates units="1/min">
                        <rate start_index="0" end_index="0" fixed_duration="false">0.0</rate>
                    </phase_transition_rates>
                </cycle>
                <death>
                    <model code="100" name="apoptosis">
                        <death_rate units="1/min">5.31667e-05</death_rate>
                        <phase_durations units="min">
                            <duration index="0" fixed_duration="true">516</duration>
                        </phase_durations>
                        <parameters>
                            <unlysed_fluid_change_rate units="1/min">0.05</unlysed_fluid_change_rate>
                            <lysed_fluid_change_rate units="1/min">0</lysed_fluid_change_rate>
                            <cytoplasmic_biomass_change_rate units="1/min">1.66667e-02</cytoplasmic_biomass_change_rate>
                            <nuclear_biomass_change_rate units="1/min">5.83333e-03</nuclear_biomass_change_rate>
                            <calcification_rate units="1/min">0</calcification_rate>
                            <relative_rupture_volume units="dimensionless">2.0</relative_rupture_volume>
                        </parameters>
                    </model>
                    <model code="101" name="necrosis">
                        <death_rate units="1/min">0.0</death_rate>
                        <phase_durations units="min">
                            <duration index="0" fixed_duration="true">0</duration>
                            <duration index="1" fixed_duration="true">86400</duration>
                        </phase_durations>
                        <parameters>
                            <unlysed_fluid_change_rate units="1/min">1.11667e-2</unlysed_fluid_change_rate>
                            <lysed_fluid_change_rate units="1/min">8.33333e-4</lysed_fluid_change_rate>
                            <cytoplasmic_biomass_change_rate units="1/min">5.33333e-5</cytoplasmic_biomass_change_rate>
                            <nuclear_biomass_change_rate units="1/min">2.16667e-3</nuclear_biomass_change_rate>
                            <calcification_rate units="1/min">0</calcification_rate>
                            <relative_rupture_volume units="dimensionless">2.0</relative_rupture_volume>
                        </parameters>
                    </model>
                </death>
                <volume>
                    <total units="micron^3">{volume}</total>
                    <fluid_fraction units="dimensionless">0.75</fluid_fraction>
                    <nuclear units="micron^3">{nuclear_volume}</nuclear>
                    <fluid_change_rate units="1/min">0.05</fluid_change_rate>
                    <cytoplasmic_biomass_change_rate units="1/min">0.0045</cytoplasmic_biomass_change_rate>
                    <nuclear_biomass_change_rate units="1/min">0.0055</nuclear_biomass_change_rate>
                    <calcified_fraction units="dimensionless">0</calcified_fraction>
                    <calcification_rate units="1/min">0</calcification_rate>
                    <relative_rupture_volume units="dimensionless">2.0</relative_rupture_volume>
                </volume>
                <mechanics>
                    <cell_cell_adhesion_strength units="micron/min">0.4</cell_cell_adhesion_strength>
                    <cell_cell_repulsion_strength units="micron/min">10.0</cell_cell_repulsion_strength>
                    <relative_maximum_adhesion_distance units="dimensionless">1.25</relative_maximum_adhesion_distance>
                    <cell_adhesion_affinities>
{adhesion_affinities}
                    </cell_adhesion_affinities>
                    <options>
                        <set_relative_equilibrium_distance enabled="false" units="dimensionless">1.8</set_relative_equilibrium_distance>
                        <set_absolute_equilibrium_distance enabled="false" units="micron">15.12</set_absolute_equilibrium_distance>
                    </options>
                    <attachment_elastic_constant units="1/min">0.01</attachment_elastic_constant>
                    <attachment_rate units="1/min">0.0</attachment_rate>
                    <detachment_rate units="1/min">0.0</detachment_rate>
                    <maximum_number_of_attachments>12</maximum_number_of_attachments>
                </mechanics>
                <motility>
                    <speed units="micron/min">{speed}</speed>
                    <persistence_time units="min">5</persistence_time>
                    <migration_bias units="dimensionless">0.0</migration_bias>
                    <options>
                        <enabled>{motility_enabled}</enabled>
                        <use_2D>true</use_2D>
                        <chemotaxis>
                            <enabled>false</enabled>
                            <substrate>oxygen</substrate>
                            <direction>1</direction>
                        </chemotaxis>
                    </options>
                </motility>
                <secretion>
                    <substrate name="oxygen">
                        <secretion_rate units="1/min">0</secretion_rate>
                        <secretion_target units="substrate density">1</secretion_target>
                        <uptake_rate units="1/min">0</uptake_rate>
                        <net_export_rate units="total substrate/min">0</net_export_rate>
                    </substrate>
                </secretion>
                <cell_interactions>
                    <apoptotic_phagocytosis_rate units="1/min">0</apoptotic_phagocytosis_rate>
                    <necrotic_phagocytosis_rate units="1/min">0</necrotic_phagocytosis_rate>
                    <other_dead_phagocytosis_rate units="1/min">0</other_dead_phagocytosis_rate>
                    <live_phagocytosis_rates>
{live_phagocytosis_rates}
                    </live_phagocytosis_rates>
                    <attack_rates>
{attack_rates}
                    </attack_rates>
                    <attack_damage_rate units="1/min">0</attack_damage_rate>
                    <attack_duration units="min">0.1</attack_duration>
                    <fusion_rates>
{fusion_rates}
                    </fusion_rates>
                </cell_interactions>
                <cell_transformations>
                    <transformation_rates>
{transformation_rates}
                    </transformation_rates>
                </cell_transformations>
                <cell_integrity>
                    <damage_rate units="1/min">0.0</damage_rate>
                    <damage_repair_rate units="1/min">0.0</damage_repair_rate>
                </cell_integrity>
            </phenotype>
            <custom_data>
{custom_data}
            </custom_data>
        </cell_definition>
"""


def build_cell_definitions_xml():
    blocks = []
    for cd_id, (name, volume, speed, is_motile, _comment) in enumerate(CELL_TYPES):
        nuclear_volume = round(volume * 0.2, 1)
        adhesion_affinities = "\n".join(
            f'                        <cell_adhesion_affinity name="{other_name}">1</cell_adhesion_affinity>'
            for other_name, *_ in CELL_TYPES
        )
        live_phagocytosis_rates = "\n".join(
            f'                        <phagocytosis_rate name="{other_name}" units="1/min">0</phagocytosis_rate>'
            for other_name, *_ in CELL_TYPES
        )
        attack_rates = "\n".join(
            f'                        <attack_rate name="{other_name}" units="1/min">0</attack_rate>'
            for other_name, *_ in CELL_TYPES
        )
        fusion_rates = "\n".join(
            f'                        <fusion_rate name="{other_name}" units="1/min">0</fusion_rate>'
            for other_name, *_ in CELL_TYPES
        )
        transformation_rates = "\n".join(
            f'                        <transformation_rate name="{other_name}" units="1/min">0</transformation_rate>'
            for other_name, *_ in CELL_TYPES
        )
        custom_data_fields = {**STUCK_THRESHOLD_CUSTOM_DATA,
                              **(FIBRE_CUSTOM_DATA if name == "fibrin_ecm" else {})}
        custom_data = "\n".join(
            f'                <{key} units="dimensionless">{value}</{key}>'
            for key, value in custom_data_fields.items()
        )
        blocks.append(CELL_DEFINITION_TEMPLATE.format(
            name=name, id=cd_id, volume=volume, nuclear_volume=nuclear_volume,
            speed=speed, motility_enabled=str(is_motile).lower(),
            adhesion_affinities=adhesion_affinities,
            live_phagocytosis_rates=live_phagocytosis_rates,
            attack_rates=attack_rates,
            fusion_rates=fusion_rates,
            transformation_rates=transformation_rates,
            custom_data=custom_data,
        ))
    return "".join(blocks)


SETTINGS_XML_TEMPLATE = """<PhysiCell_settings version="devel-version">

    <domain>
        <x_min>-{half_width}</x_min>
        <x_max>{half_width}</x_max>
        <y_min>-{half_width}</y_min>
        <y_max>{half_width}</y_max>
        <z_min>-10.0</z_min>
        <z_max>10.0</z_max>
        <dx>20.0</dx>
        <dy>20.0</dy>
        <dz>20.0</dz>
        <use_2D>true</use_2D>
    </domain>

    <overall>
        <max_time units="min">1440</max_time>
        <time_units>min</time_units>
        <space_units>micron</space_units>
        <dt_diffusion units="min">0.01</dt_diffusion>
        <dt_mechanics units="min">0.1</dt_mechanics>
        <dt_phenotype units="min">6</dt_phenotype>
    </overall>

    <parallel>
        <omp_num_threads>1</omp_num_threads>
    </parallel>

    <save>
        <folder>output</folder>
        <full_data>
            <interval units="min">60</interval>
            <enable>true</enable>
        </full_data>
        <SVG>
            <interval units="min">60</interval>
            <enable>true</enable>
        </SVG>
        <legacy_data>
            <enable>false</enable>
        </legacy_data>
    </save>

    <options>
        <legacy_random_points_on_sphere_in_divide>false</legacy_random_points_on_sphere_in_divide>
        <virtual_wall_at_domain_edge>true</virtual_wall_at_domain_edge>
        <disable_automated_spring_adhesions>false</disable_automated_spring_adhesions>
        <random_seed>0</random_seed>
    </options>

    <microenvironment_setup>
        <variable name="oxygen" units="mmHg" ID="0">
            <physical_parameter_set>
                <diffusion_coefficient units="micron^2/min">1e5</diffusion_coefficient>
                <decay_rate units="1/min">0.1</decay_rate>
            </physical_parameter_set>
            <initial_condition units="mmHg">38</initial_condition>
            <Dirichlet_boundary_condition units="mmHg" enabled="true">38</Dirichlet_boundary_condition>
        </variable>
        <options>
            <calculate_gradients>true</calculate_gradients>
            <track_internalized_substrates_in_each_agent>false</track_internalized_substrates_in_each_agent>
        </options>
    </microenvironment_setup>

    <cell_definitions>
{cell_definitions}
    </cell_definitions>

    <initial_conditions>
        <cell_positions type="csv" enabled="true">
            <folder>./config</folder>
            <filename>cells.csv</filename>
        </cell_positions>
    </initial_conditions>

    <cell_rules>
        <rulesets>
            <ruleset protocol="CBHG" version="3.0" format="csv" enabled="true">
                <folder>./config</folder>
                <filename>cell_rules.csv</filename>
            </ruleset>
        </rulesets>
        <settings />
    </cell_rules>

    <user_parameters>
        <random_seed type="int" units="none" description="">0</random_seed>
    </user_parameters>

</PhysiCell_settings>
"""


if __name__ == "__main__":
    xml = SETTINGS_XML_TEMPLATE.format(
        half_width=DOMAIN_HALF_WIDTH,
        cell_definitions=build_cell_definitions_xml(),
    )
    config_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "config")
    out_path = os.path.join(config_dir, "PhysiCell_settings.xml")
    with open(out_path, "w") as f:
        f.write(xml)
    print(f"wrote {out_path}")

    rules_path = os.path.join(config_dir, "cell_rules.csv")
    with open(rules_path, "w") as f:
        for row in CELL_RULES:
            f.write(",".join(str(field) for field in row) + "\n")
    print(f"wrote {rules_path}")
