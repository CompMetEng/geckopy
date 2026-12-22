"""Generate commented TOML templates from the adapter schema.

The pydantic schema in `params.py` is the single source of truth for
parameter names, types, defaults, and descriptions. This module walks
that schema and emits a TOML file where every field is either:
uncommented with a placeholder (for required fields), or commented out
showing its default value (for optional fields). Field descriptions
are emitted as TOML comments above each field.

Ported from GECKO MATLAB: src/deprecated/adapterTemplate.m.
"""
from __future__ import annotations

import inspect
from pathlib import Path
from typing import Any, Literal, get_args, get_origin

from pydantic import BaseModel

from .params import ModelParameters

#: The layout version of the project folder that ``geckopy init`` writes.
PROJECT_FORMAT = 4
_INJECTED_FIELDS = {"path"}  # loader injects at runtime, never in template
_REQUIRED_PLACEHOLDERS = {
    "conv_gem": '"models/REPLACE_ME.xml"',
    "org_name": '"REPLACE_ME"',
}
# Keys written uncommented, with the comment of GECKO's adapterTemplate.toml.
_SET_IN_TEMPLATE = {
    ("kegg", "id"): [
        "# KEGG organism code, from https://www.genome.jp/kegg/catalog/org_list.html,",
        '# for example "sce" for Saccharomyces cerevisiae. Empty: KEGG is not used.',
    ],
    ("uniprot", "id"): [
        '# "proteome" (https://www.uniprot.org/proteomes/) or "taxonomy"',
        "# (https://www.uniprot.org/taxonomy), and the matching identifier, for",
        '# example "559292" (taxonomy) or "UP000002311" (proteome) for',
        "# Saccharomyces cerevisiae. Required unless data/uniprot.tsv is provided.",
    ],
}

# Written last: [kcat_sources.<name>] tables follow every other section's keys.
_KCAT_SOURCES_EXAMPLE = [
    "# Settings per kcat source. A preset sets the keys it needs; a table here",
    "# overrides only the keys it sets. The keys each source reads:",
    "# [kcat_sources.brenda]",
    '# aggregation = "median"    # "max" or "median"',
    "# force_wildcard_level = 0",
    "# [kcat_sources.ec_tree]",
    "# k = 5",
    "# [kcat_sources.homologs]",
    "# k = 5",
    "# min_identity = 0.4",
    "# coverage = 0.8",
    "# [kcat_sources.okp]",
    '# method = "KinForm-H"   # the default method of kcats_from_okp',
    "",
]


def _format_toml_value(value: Any) -> str | None:
    """Format a Python value as a TOML literal, or None if unrepresentable."""
    if value is None:
        return None
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, str):
        return f'"{value}"'
    if isinstance(value, Path):
        return f'"{value.as_posix()}"'
    if isinstance(value, (int, float)):
        return repr(value)
    if isinstance(value, (list, tuple)):
        parts = [_format_toml_value(v) for v in value]
        if any(p is None for p in parts):
            return None
        return "[" + ", ".join(parts) + "]"
    if isinstance(value, BaseModel):
        value = value.model_dump()
    if isinstance(value, dict):
        formatted_items = [
            (k, _format_toml_value(v)) for k, v in value.items()
        ]
        if any(fv is None for _, fv in formatted_items):
            return None
        return "{ " + ", ".join(f"{k} = {fv}" for k, fv in formatted_items) + " }"
    return None


def _annotation_hint(annotation: Any) -> str:
    """Extra comment hint; currently only for Literal types."""
    if get_origin(annotation) is Literal:
        choices = ", ".join(repr(a) for a in get_args(annotation))
        return f"One of: {choices}"
    return ""


def _emit_scalar(
    name: str, *,
    description: str | None,
    annotation: Any,
    default_value: Any,
    required: bool,
    placeholder: str | None = None,
) -> list[str]:
    lines: list[str] = []
    if description:
        lines.append(f"# {description}")
    hint = _annotation_hint(annotation)
    if hint:
        lines.append(f"# {hint}")

    if required:
        assert placeholder is not None
        lines.append(f"{name} = {placeholder}")
    else:
        formatted = _format_toml_value(default_value)
        if formatted is None:
            lines.append(f"# {name} =")
        else:
            lines.append(f"# {name} = {formatted}")
    lines.append("")
    return lines


def _is_nested_model(annotation: Any) -> bool:
    return inspect.isclass(annotation) and issubclass(annotation, BaseModel)


def generate_template_toml(*, project_name: str = "my-ecmodel") -> str:
    """Generate a commented TOML template for a new ecModel project.

    Every section of the schema is emitted, evotune kcat tuning
    hyperparameters included; optional fields are commented out at
    their defaults, so the template doubles as the reference for what
    can be set. The organism identifiers ``[kegg] id`` and ``[uniprot] id``
    are written uncommented and empty, with an example in the comment, and
    ``project_format = 4`` is written uncommented.

    Parameters
    ----------
    project_name
        Name written into the template's header comment.

    Returns
    -------
    str
        The full TOML template text, ending in a newline.
    """
    lines: list[str] = [
        f"# Adapter configuration for: {project_name}",
        "# Uncomment and edit lines below to override defaults.",
        "# Required fields are already uncommented.",
        "",
    ]

    top_level: list[tuple[str, Any]] = []
    sections: list[tuple[str, type[BaseModel]]] = []

    for name, field in ModelParameters.model_fields.items():
        if name in _INJECTED_FIELDS or name == "kcat_sources":
            continue
        if _is_nested_model(field.annotation):
            sections.append((name, field.annotation))
        else:
            top_level.append((name, field))

    # TOML requires top-level keys before any [section].
    for name, field in top_level:
        if name == "project_format":
            # A new project has the current layout, so geckopy upgrade has nothing to do.
            lines.extend([f"# {field.description}", f"{name} = {PROJECT_FORMAT}", ""])
        elif field.is_required():
            placeholder = _REQUIRED_PLACEHOLDERS.get(name, '"..."')
            lines.extend(_emit_scalar(
                name, description=field.description,
                annotation=field.annotation, default_value=None,
                required=True, placeholder=placeholder,
            ))
        else:
            lines.extend(_emit_scalar(
                name, description=field.description,
                annotation=field.annotation, default_value=field.default,
                required=False,
            ))

    for name, model_cls in sections:
        lines.append(f"[{name}]")
        instance = model_cls()
        tables: list[tuple[str, Any]] = []
        for sub_name, sub_field in model_cls.model_fields.items():
            value = getattr(instance, sub_name)
            if isinstance(value, dict) and value and all(isinstance(v, BaseModel) for v in value.values()):
                tables.append((sub_name, sub_field))  # written last: sub-tables follow the section's keys
                continue
            if (name, sub_name) in _SET_IN_TEMPLATE:
                value = _format_toml_value(getattr(instance, sub_name))
                lines.extend([*_SET_IN_TEMPLATE[(name, sub_name)], f"{sub_name} = {value}", ""])
                continue
            lines.extend(_emit_scalar(
                sub_name, description=sub_field.description,
                annotation=sub_field.annotation,
                default_value=getattr(instance, sub_name),
                required=False,
            ))
        for sub_name, sub_field in tables:
            lines.append(f"# {sub_field.description}")
            for group, rule in getattr(instance, sub_name).items():
                lines.append(f"# [{name}.{sub_name}.{group}]")
                lines.extend(f"# {key} = {_format_toml_value(val)}" for key, val in rule.model_dump().items())
                lines.append("")

    lines.extend(_KCAT_SOURCES_EXAMPLE)
    return "\n".join(lines) + "\n"
