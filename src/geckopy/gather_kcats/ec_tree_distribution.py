"""The BRENDA measurements behind the EC-tree estimate of reactions.

:func:`ec_tree_measurements` collects, for each selected reaction, the
measurements of the EC number that the EC-tree estimate uses at three
levels, and places the selected BRENDA kcat of the reaction in their
distribution. :func:`plot_kcat_distribution` draws one reaction. GECKO has
the same functions as ``ecTreeMeasurements`` and ``plotKcatDistribution``.
"""
from __future__ import annotations

import logging
from pathlib import Path
from typing import TYPE_CHECKING, NamedTuple, Optional, Sequence

import numpy as np
import pandas as pd

from .ec_tree import ECTree
from .kcat_source_format import parse_kcat_source
from .kcat_sources import load_kcat_source

if TYPE_CHECKING:
    from matplotlib.figure import Figure

    from ..adapter import ModelAdapter
    from ..ec_model.ec_model import EcModel

logger = logging.getLogger(__name__)

LEVELS = (4, 3, 2)
_STATS = ("n", "min", "q25", "median", "q75", "max", "brenda_percentile")


class EcTreeMeasurements(NamedTuple):
    """Result of :func:`ec_tree_measurements`: ``summary`` and ``measurements``."""

    summary: pd.DataFrame
    measurements: Optional[pd.DataFrame]


def _codes(value) -> str:
    """The EC numbers of one reaction as one ``;`` separated string."""
    if isinstance(value, str):
        return value
    if isinstance(value, (list, tuple)):
        return ";".join(str(v) for v in value)
    return ""


def _cut(ec: pd.Series, depth: int) -> pd.Series:
    """The EC numbers cut to their first ``depth`` levels, cut once per unique code."""
    if depth == 4:
        return ec
    codes, uniques = pd.factorize(ec)
    cut = np.array([".".join(u.split(".")[:depth]) for u in uniques], dtype=object)
    return pd.Series(cut[codes], index=ec.index)


def _percentile(sorted_values: np.ndarray, x: float) -> float:
    """The percentage of the sorted values below ``x``, with ties counted half."""
    if np.isnan(x):
        return np.nan
    below = np.searchsorted(sorted_values, x, side="left")
    up_to = np.searchsorted(sorted_values, x, side="right")
    return 100.0 * (below + 0.5 * (up_to - below)) / len(sorted_values)


def _ec_tree_k(adapter: "ModelAdapter") -> float:
    from .kcat_assignment import kcat_assignment_config

    return float(kcat_assignment_config(adapter).sources.get("ec_tree", {}).get("k", 5))


def _selected_brenda(model: "EcModel", rows: np.ndarray, source: str, adapter: "ModelAdapter"):
    """The highest origin 1 kcat without EC wildcards of the BRENDA source file
    for each of the rows, and its substrate."""
    ec_rxns = [model.ec.rxns[i] for i in rows]
    kcat = np.full(len(rows), np.nan)
    substrate = [""] * len(rows)
    ec = [""] * len(rows)
    try:
        kcat_list, _ = load_kcat_source(model, source, adapter=adapter)
    except FileNotFoundError:
        return kcat, substrate, ec
    position = {r: j for j, r in enumerate(ec_rxns)}
    use = ((kcat_list["origin"] == 1) & (kcat_list["wildcard_level"] == 0) & (kcat_list["kcat"] > 0)
           & kcat_list["rxn_id"].isin(position))
    for rxn, value, subs, code in zip(kcat_list.loc[use, "rxn_id"], kcat_list.loc[use, "kcat"],
                                      kcat_list.loc[use, "substrates"], kcat_list.loc[use, "eccode"]):
        j = position[rxn]
        if np.isnan(kcat[j]) or value > kcat[j]:
            kcat[j] = value
            substrate[j] = "; ".join(subs)
            ec[j] = code if isinstance(code, str) else ""
    return kcat, substrate, ec


def _reaction_substrates(model: "EcModel", ec_rxns: Sequence[str]) -> list[str]:
    """The substrates of the model reactions of the ``model.ec`` reactions."""
    out = []
    for rxn in ec_rxns:
        name = rxn[4:] if model.ec.gecko_light else rxn
        try:
            reaction = model.reactions.get_by_id(name)
        except KeyError:
            out.append("")
            continue
        out.append("; ".join(m.name for m, c in reaction.metabolites.items()
                             if c < 0 and not m.id.startswith("prot_")))
    return out


def _supporting_measurements(table: pd.DataFrame, kcat: np.ndarray, brenda, substrate, ec):
    """The measurements with the EC number and substrate of the selected BRENDA
    kcat of each row, and their summary."""
    n_rows = len(brenda)
    support: list[Optional[np.ndarray]] = [None] * n_rows
    columns = {"n": np.zeros(n_rows, dtype=int), "organisms": [""] * n_rows,
               "median": np.full(n_rows, np.nan), "max": np.full(n_rows, np.nan),
               "aggregate": [""] * n_rows}
    if "substrate" not in table or not len(table):
        return support, columns
    measured = (table["ec"].astype(str).str.strip() + "|"
                + table["substrate"].fillna("").astype(str).str.strip().str.lower())
    groups = pd.Series(np.arange(len(table))).groupby(measured.to_numpy()).indices
    for i in range(n_rows):
        if np.isnan(brenda[i]) or not substrate[i]:
            continue
        keys = [f"{e.strip()}|{s.strip().lower()}" for e in ec[i].split(";") for s in substrate[i].split(";")]
        found = [groups[key] for key in keys if key in groups]
        if not found:
            continue
        idx = np.unique(np.concatenate(found))
        support[i] = idx
        values = kcat[idx]
        columns["n"][i] = len(values)
        columns["median"][i] = np.median(values)
        columns["max"][i] = values.max()
        names = []
        if np.isclose(brenda[i], columns["median"][i], rtol=1e-6, atol=0):
            names.append("median")
        if np.isclose(brenda[i], columns["max"][i], rtol=1e-6, atol=0):
            names.append("max")
        columns["aggregate"][i] = " and ".join(names)
        if "organism" in table:
            columns["organisms"][i] = "; ".join(sorted(set(table["organism"].iloc[idx].dropna().astype(str))))
    return support, columns


def ec_tree_measurements(
    model: "EcModel",
    *,
    rxns=None,
    k: Optional[float] = None,
    measurements: Optional[pd.DataFrame] = None,
    brenda_source: str = "brenda",
    detail: bool = False,
    save_as: Optional[str | Path] = None,
    adapter: Optional["ModelAdapter"] = None,
) -> EcTreeMeasurements:
    """Show the BRENDA measurements behind the EC-tree estimate of reactions.

    For each selected ``model.ec`` reaction, takes the EC number that the
    EC-tree estimate uses (the one with most measurements, see
    :class:`~geckopy.gather_kcats.ec_tree.ECTree`) and collects the wild-type
    BRENDA measurements at three levels: the full EC number (level 4), its
    3-digit class (level 3) and its 2-digit class (level 2). Each class level
    contains the measurements of the deeper levels.

    The selected BRENDA kcat of the reaction is placed in each of these
    distributions. It is the highest value of the ``brenda`` source rows of
    the reaction with origin 1 and no EC wildcards (the organism's own value
    on the reaction's substrate, see
    :func:`~geckopy.gather_kcats.kcats_from_brenda`), read from
    ``data/kcats``. It can differ from the kcat in the model when a preset
    aggregates by the median or another source takes precedence. A reaction
    without such a row, or a project without the brenda source file, has no
    selected BRENDA kcat and its ``brenda`` columns are NaN.

    To judge how representative the selected BRENDA kcat is, the summary also
    gives the EC code it was found under, the substrates of the reaction in
    the model, and the measurements of the measurement table with the same EC
    number and one of the same substrates (names compared without case): their
    number, organisms, median and maximum, and whether the selected kcat
    equals the median or the maximum. The measurements come from all
    organisms, while a selected BRENDA kcat is the value of the model
    organism, and it is divided by the stoichiometric coefficient of its
    substrate, so the selected kcat need not equal any of them. A BRENDA row
    with several substrates or EC codes (separated by ``;``) is matched on
    each of them. The substrate names are compared as text, so a synonym is
    not matched and gives no supporting measurements.

    Parameters
    ----------
    model
        EcModel with EC numbers (``model.ec.eccodes``).
    rxns
        Reactions to include, as in :func:`~geckopy.gather_kcats.kcat_evidence`
        (default: all, which gives a model-wide report; an empty list selects
        no reaction). Rows follow the order of ``model.ec.rxns``; a conventional
        name selects every isozyme row of the reaction.
    k
        Shrinkage constant of the EC-tree estimate (default:
        ``[kcat_sources.ec_tree] k`` of the adapter, or 5).
    measurements
        BRENDA measurement table with ``ec`` and ``log10_kcat``, and optionally
        ``kcat`` (default: the adapter's table).
    brenda_source
        Name of the BRENDA source file in ``data/kcats``.
    detail
        Also return the measurements, which for a whole model are one row per
        measurement and level for every reaction.
    save_as
        Path to write ``summary`` to as a tab-separated file.
    adapter
        Model adapter (default: ``model.adapter``).

    Returns
    -------
    EcTreeMeasurements
        ``summary``: one row per selected reaction, with ``ec_rxn``, ``ec`` (the
        EC number used), ``depth`` (the deepest EC level with measurements),
        ``estimate`` (the EC-tree kcat), ``brenda`` (the selected BRENDA kcat),
        ``brenda_substrate``, ``rxn_substrates`` (the substrates of the reaction
        in the model without the protein metabolites, separated by ``; ``),
        ``brenda_ec`` (the EC code of the
        selected BRENDA row), ``brenda_support_n`` (number of measurements with
        that EC and substrate), ``brenda_support_organisms`` (their organisms),
        ``brenda_support_median``, ``brenda_support_max`` (their kcats),
        ``brenda_aggregate`` (``median``, ``max``, ``median and max`` or empty
        for which of these the selected BRENDA kcat equals) and, for each level ``L`` in 4, 3 and 2,
        ``n_L`` (number of measurements), ``min_L``, ``q25_L``, ``median_L``,
        ``q75_L``, ``max_L`` (kcats in 1/s) and ``brenda_percentile_L`` (the
        percentage of the level's measurements below the selected BRENDA kcat,
        with ties counted half). ``measurements``: with ``detail``, one row per
        measurement and level, with ``ec_rxn``, ``level``, ``ec``, ``kcat``,
        ``log10_kcat``, ``supports_selected`` (true for a measurement counted
        in ``brenda_support_n``) and the ``substrate``, ``organism`` and ``uniprot``
        columns of the table; otherwise None.
    """
    from .evidence import _select_rows
    from .kcats_from import _adapter, _measurements

    adapter = _adapter(model, adapter, "ec_tree_measurements needs params.path")
    rows = _select_rows(model, rxns, None, None)
    n_rows = len(rows)
    ec_rxns = [model.ec.rxns[i] for i in rows]
    if k is None:
        k = _ec_tree_k(adapter)
    if not k > 0:
        raise ValueError("k must be a positive number")
    if measurements is None:
        measurements = (_measurements(adapter) if n_rows
                        else pd.DataFrame({"ec": pd.Series(dtype=str), "log10_kcat": pd.Series(dtype=float)}))
    table = measurements.reset_index(drop=True)
    kcat = (table["kcat"] if "kcat" in table else 10.0 ** table["log10_kcat"]).to_numpy(dtype=float)
    log10_kcat = table["log10_kcat"].to_numpy(dtype=float)

    if len(table):
        tree = ECTree(table, k=k)
        estimates = [tree.estimate(_codes(model.ec.eccodes[i])) for i in rows]
    else:
        estimates = [(np.nan, 0, 0, "")] * n_rows
    depth = np.array([e[2] for e in estimates], dtype=int)
    ec_used = [e[3] for e in estimates]
    estimate = np.where(depth > 0, 10.0 ** np.array([e[0] for e in estimates], dtype=float), np.nan)
    brenda, brenda_substrate, brenda_ec = _selected_brenda(model, rows, brenda_source, adapter)
    support, support_columns = _supporting_measurements(table, kcat, brenda, brenda_substrate, brenda_ec)

    summary = pd.DataFrame({"ec_rxn": ec_rxns, "ec": ec_used, "depth": depth, "estimate": estimate,
                            "brenda": brenda, "brenda_substrate": brenda_substrate,
                            "rxn_substrates": _reaction_substrates(model, ec_rxns), "brenda_ec": brenda_ec,
                            "brenda_support_n": support_columns["n"],
                            "brenda_support_organisms": support_columns["organisms"],
                            "brenda_support_median": support_columns["median"],
                            "brenda_support_max": support_columns["max"],
                            "brenda_aggregate": support_columns["aggregate"]})
    members: dict[int, list[Optional[np.ndarray]]] = {}
    ec_series = table["ec"].astype(str) if len(table) else pd.Series(dtype=object)
    for level in LEVELS:
        stats = np.full((n_rows, len(_STATS)), np.nan)
        stats[:, 0] = 0
        if len(table):
            codes, uniques = pd.factorize(_cut(ec_series, level))
            order = np.argsort(codes, kind="stable")
            bounds = np.searchsorted(codes[order], np.arange(len(uniques) + 1))
            position = {u: j for j, u in enumerate(uniques)}
            wanted = [position.get(e if level == 4 else ".".join(e.split(".")[:level]), -1) if e else -1
                      for e in ec_used]
        else:
            wanted = [-1] * n_rows
        members[level] = [None] * n_rows
        cache: dict[int, np.ndarray] = {}
        for i, u in enumerate(wanted):
            if u < 0:
                continue
            if u not in cache:
                cache[u] = order[bounds[u]:bounds[u + 1]]
            idx = cache[u]
            values = np.sort(kcat[idx])
            stats[i, :6] = (len(values), values[0], np.quantile(values, 0.25), np.median(values),
                            np.quantile(values, 0.75), values[-1])
            stats[i, 6] = _percentile(values, brenda[i])
            members[level][i] = idx
        for name, column in zip(_STATS, stats.T):
            summary[f"{name}_{level}"] = column

    long = None
    if detail:
        index, rxn_of, level_of = [], [], []
        for level in LEVELS:
            for i, idx in enumerate(members[level]):
                if idx is not None:
                    index.append(idx)
                    rxn_of.append(np.full(len(idx), i))
                    level_of.append(np.full(len(idx), level))
        if index:
            index, rxn_of, level_of = np.concatenate(index), np.concatenate(rxn_of), np.concatenate(level_of)
        else:
            index = rxn_of = level_of = np.array([], dtype=int)
        supports = np.zeros(len(index), dtype=bool)
        for i in np.flatnonzero(support_columns["n"] > 0):
            at = rxn_of == i
            supports[at] = np.isin(index[at], support[i])
        long = pd.DataFrame({"ec_rxn": np.array(ec_rxns, dtype=object)[rxn_of], "level": level_of,
                             "ec": table["ec"].to_numpy(dtype=object)[index] if len(table) else [],
                             "kcat": kcat[index], "log10_kcat": log10_kcat[index],
                             "supports_selected": supports})
        for column in ("substrate", "organism", "uniprot"):
            if column in table:
                long[column] = table[column].to_numpy(dtype=object)[index]
    if save_as is not None:
        summary.to_csv(save_as, sep="\t", index=False)
    return EcTreeMeasurements(summary, long)


def plot_kcat_distribution(
    model: "EcModel",
    rxn: str,
    *,
    sources: Sequence[str] = (),
    measurements: Optional[pd.DataFrame] = None,
    k: Optional[float] = None,
    brenda_source: str = "brenda",
    save_as: Optional[str | Path] = None,
    adapter: Optional["ModelAdapter"] = None,
) -> "Figure":
    """Plot a reaction's kcats against its EC-tree measurements.

    Draws, for one ``model.ec`` reaction, the distribution of the BRENDA
    measurements of its EC number in three panels: the full EC number, its
    3-digit class and its 2-digit class (see :func:`ec_tree_measurements`). The
    x axis is log10 kcat. Vertical lines mark the selected BRENDA kcat, the
    EC-tree estimate, the current kcat of the model and, for a tuned reaction,
    the kcat before tuning. A marker without a value for the reaction is left
    out. Needs matplotlib.

    Parameters
    ----------
    model
        EcModel with EC numbers.
    rxn
        A name of ``model.ec.rxns`` or a conventional reaction name that
        selects one row of ``model.ec.rxns``.
    sources
        Names of source files in ``data/kcats`` whose median kcat for the
        reaction is marked too, for example ``["dlkcat", "okp_kinform_h"]``.
    measurements, k, brenda_source, adapter
        As in :func:`ec_tree_measurements`.
    save_as
        Path of an image file to write the figure to (for example ``rxn.png``).

    Returns
    -------
    matplotlib.figure.Figure
        The figure; it is not registered with pyplot.
    """
    from matplotlib.figure import Figure

    from .kcats_from import _adapter

    adapter = _adapter(model, adapter, "plot_kcat_distribution needs params.path")
    result = ec_tree_measurements(model, rxns=[rxn], k=k, measurements=measurements,
                                  brenda_source=brenda_source, detail=True, adapter=adapter)
    summary, long = result.summary, result.measurements
    if len(summary) != 1:
        raise ValueError(f"{rxn} selects {len(summary)} rows of model.ec.rxns; give the name of one row "
                         f"(for example one isozyme of the reaction).")
    row = summary.iloc[0]
    if row["depth"] == 0:
        raise ValueError(f"No BRENDA measurements for the EC number of {rxn}.")
    i = list(model.ec.rxns).index(row["ec_rxn"])
    markers = [("selected BRENDA", row["brenda"], "#d95319", "-"),
               ("EC-tree estimate", row["estimate"], "#0072bd", "--"),
               ("current kcat", float(model.ec.kcat[i]), "black", "-")]
    prior = parse_kcat_source(model.ec.source[i]).prior
    if prior is not None:
        markers.append(("before tuning", prior, "gray", ":"))
    palette = ["#7e2f8e", "#77ac30", "#4dbeee", "#a2142f", "#edb120"]
    for j, name in enumerate(sources):
        kcat_list, _ = load_kcat_source(model, name, adapter=adapter)
        value = kcat_list.loc[kcat_list["rxn_id"] == row["ec_rxn"], "kcat"].median()
        markers.append((name, value, palette[j % len(palette)], "-."))
    markers = [m for m in markers if m[1] is not None and not np.isnan(m[1]) and m[1] > 0]

    values = long["log10_kcat"].to_numpy(dtype=float)
    low = np.floor(min([values.min()] + [np.log10(m[1]) for m in markers]))
    high = np.ceil(max([values.max()] + [np.log10(m[1]) for m in markers]))
    if low == high:
        low, high = low - 1, high + 1
    edges = np.linspace(low, high, 31)
    names = {4: "full EC number", 3: "3-digit class", 2: "2-digit class"}
    figure = Figure(figsize=(7.5, 6.5), layout="constrained")
    axes = figure.subplots(3, 1, sharex=True)
    for ax, level in zip(axes, LEVELS):
        at_level = long["level"] == level
        ax.hist(long.loc[at_level, "log10_kcat"], bins=edges, color="0.7", edgecolor="white",
                label="BRENDA measurements")
        supporting = long.loc[at_level & long["supports_selected"], "log10_kcat"]
        if len(supporting):
            ax.hist(supporting, bins=edges, color="#edb120", edgecolor="white",
                    label="same EC and substrate as selected BRENDA")
        for name, value, color, style in markers:
            ax.axvline(np.log10(value), color=color, linestyle=style, linewidth=1.8, label=f"{name} ({value:.3g})")
        ec = row["ec"]
        label = ec if level == 4 or level > len(ec.split(".")) else ".".join(ec.split(".")[:level]) + ".-"
        ax.set_title(f"{names[level]}: {label}, n = {int(row[f'n_{level}'])}", fontsize=10)
        ax.set_ylabel("measurements")
        percentile = row[f"brenda_percentile_{level}"]
        if not np.isnan(percentile):
            ax.text(0.01, 0.92, f"selected BRENDA at percentile {percentile:.0f}", transform=ax.transAxes,
                    ha="left", va="top", fontsize=9)
        ax.set_xlim(edges[0], edges[-1])
    axes[0].legend(loc="upper left", bbox_to_anchor=(1.01, 1.0), frameon=False)
    axes[-1].set_xlabel("log10 kcat (1/s)")
    if np.isnan(row["brenda"]):
        info = "no selected BRENDA kcat"
    else:
        info = f"selected BRENDA: EC {row['brenda_ec']}, substrate {row['brenda_substrate']}"
        if row["brenda_support_n"] > 0:
            info += (f"; {row['brenda_support_n']} measurements ({row['brenda_support_organisms']}); "
                     f"reaction substrates: {row['rxn_substrates']}")
    figure.suptitle(f"{row['ec_rxn']}\n{info}", fontsize=9)
    if save_as is not None:
        figure.savefig(save_as, dpi=200)
    return figure
