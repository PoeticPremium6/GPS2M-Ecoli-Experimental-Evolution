from __future__ import annotations
import hashlib
import numpy as np
import pandas as pd

SEED = 20260730
N_CONTROLS = 20

def stable_hash(text: str) -> int:
    return int(
        hashlib.sha256(text.encode("utf-8")).hexdigest()[:16],
        16,
    )


def deterministic_controls(
    pool: pd.DataFrame,
    mutation_id: str,
    n: int,
) -> pd.DataFrame:
    if pool.empty:
        return pool
    keys = (
        pool["pdb_id"].astype(str)
        + "|"
        + pool["selected_chain_id"].astype(str)
        + "|"
        + pool["pdb_residue_number"].astype(str)
        + "|"
        + pool["insertion_code"].astype(str)
    )
    scores = keys.map(
        lambda value: stable_hash(
            f"{SEED}|{mutation_id}|{value}"
        )
    )
    selected_index = scores.nsmallest(
        min(n, len(pool))
    ).index
    return pool.loc[selected_index].copy()


def choose_match_pool(
    chain_pool: pd.DataFrame,
    case_aa: str,
    case_class: str,
    decile: int,
    target: int,
) -> tuple[int, str, pd.DataFrame]:
    low = max(1, decile - 1)
    high = min(10, decile + 1)

    candidates = [
        (
            1,
            "exact_amino_acid_same_decile",
            chain_pool[
                chain_pool["aa1"].eq(case_aa)
                & chain_pool[
                    "chain_position_decile"
                ].eq(decile)
            ],
        ),
        (
            2,
            "exact_amino_acid_adjacent_decile",
            chain_pool[
                chain_pool["aa1"].eq(case_aa)
                & chain_pool[
                    "chain_position_decile"
                ].between(low, high)
            ],
        ),
        (
            3,
            "exact_amino_acid_any_position",
            chain_pool[
                chain_pool["aa1"].eq(case_aa)
            ],
        ),
        (
            4,
            "amino_acid_class_adjacent_decile",
            chain_pool[
                chain_pool["aa_class"].eq(case_class)
                & chain_pool[
                    "chain_position_decile"
                ].between(low, high)
            ],
        ),
        (
            5,
            "amino_acid_class_any_position",
            chain_pool[
                chain_pool["aa_class"].eq(case_class)
            ],
        ),
        (
            6,
            "any_amino_acid_adjacent_decile",
            chain_pool[
                chain_pool[
                    "chain_position_decile"
                ].between(low, high)
            ],
        ),
        (
            7,
            "any_nonmutated_residue_same_chain",
            chain_pool,
        ),
    ]

    for tier, label, candidate in candidates:
        if len(candidate) >= target:
            return tier, label, candidate

    tier, label, candidate = max(
        candidates,
        key=lambda item: len(item[2]),
    )
    return tier, label, candidate


def build_matched_controls(
    mutations: pd.DataFrame,
    residue: pd.DataFrame,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    nonmutated = residue[
        residue["is_adaptive_mutation"].eq(0)
    ].copy()
    chain_groups = {
        key: group.copy()
        for key, group in nonmutated.groupby(
            "chain_id",
            sort=False,
        )
    }

    controls = []
    match_rows = []

    control_columns = [
        "pdb_id",
        "selected_chain_id",
        "pdb_residue_number",
        "insertion_code",
        "residue_name",
        "aa1",
        "aa_class",
        "chain_id",
        "chain_position_decile",
        "assembly_source",
        "interface_contact_5a",
        "interface_near_8a",
        "transition_metal_near_8a",
        "transition_metal_near_10a",
        "metal_adjacent_interface_8a",
        "metal_adjacent_interface_10a",
        "direct_transition_contact_3a",
        "interface_only_8a",
        "metal_near_only_8a",
        "neither_interface_nor_metal_8a",
    ]

    for row in mutations.itertuples(index=False):
        chain_pool = chain_groups.get(
            row.chain_id,
            pd.DataFrame(columns=residue.columns),
        )
        tier, label, candidate = choose_match_pool(
            chain_pool=chain_pool,
            case_aa=str(row.case_aa1),
            case_class=str(row.case_aa_class),
            decile=int(row.chain_position_decile),
            target=N_CONTROLS,
        )
        selected = deterministic_controls(
            candidate,
            mutation_id=str(row.mutation_id),
            n=N_CONTROLS,
        )
        if not selected.empty:
            selected = selected[
                control_columns
            ].copy()
            selected["stratum_id"] = row.mutation_id
            selected["case_uniprot_accession"] = (
                row.uniprot_accession
            )
            selected["case_cohorts"] = row.cohorts
            selected["case_mutation_event_count"] = (
                row.mutation_event_count
            )
            selected["match_tier"] = tier
            selected["match_label"] = label
            selected["control_rank"] = np.arange(
                1,
                len(selected) + 1,
            )
            controls.append(selected)

        match_rows.append({
            "stratum_id": row.mutation_id,
            "uniprot_accession": row.uniprot_accession,
            "pdb_id": row.pdb_id,
            "selected_chain_id": row.selected_chain_id,
            "case_aa1": row.case_aa1,
            "case_aa_class": row.case_aa_class,
            "case_position_decile": int(
                row.chain_position_decile
            ),
            "match_tier": tier,
            "match_label": label,
            "candidate_pool_size": int(len(candidate)),
            "selected_control_count": int(len(selected)),
        })

    control_frame = (
        pd.concat(controls, ignore_index=True)
        if controls else pd.DataFrame()
    )
    match_frame = pd.DataFrame(match_rows)
    return control_frame, match_frame

