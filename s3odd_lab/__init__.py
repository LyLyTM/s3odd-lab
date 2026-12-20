"""s3odd-lab: exact simulation of the odd-order convex geometric S_3
extremal problem (arXiv:2612.28583)."""

from .core import (  # noqa: F401
    all_forms,
    canonical,
    chords_cross,
    classification_check,
    compatibility,
    conflict_degrees,
    conflict_pairs,
    count_families_of_size,
    cut_heights,
    descending_runs,
    dihedral_images,
    ears,
    even_family,
    ex_formula,
    extremal_families,
    family_stats,
    form_family,
    form_orbits,
    forms_s3,
    greedy_maximal,
    is_ear,
    is_maximal,
    is_s3_free,
    local_search,
    page,
    saturation_number,
    tri_type,
    triangles,
)

__version__ = "0.1.0"
