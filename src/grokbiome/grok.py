"""Optional narrative from the xAI Grok API.

The model is only asked to explain numbers that this package already computed.
Tool calls may look up the local library. They cannot change those numbers.
Without XAI_API_KEY, or with --offline, a deterministic template is used.
"""

from __future__ import annotations

import hashlib
import json
import os
import urllib.error
import urllib.request
from pathlib import Path

DEFAULT_MODEL = "grok-4.7"
API_URL = "https://api.x.ai/v1/chat/completions"

NARRATIVE_SCHEMA = {
    "type": "object",
    "additionalProperties": False,
    "required": ["summary", "culturomics_interpretation", "unknowns", "clinical_disclaimer"],
    "properties": {
        "summary": {"type": "string"},
        "culturomics_interpretation": {"type": "string"},
        "unknowns": {"type": "array", "items": {"type": "string"}},
        "clinical_disclaimer": {"type": "string"},
    },
}

SYSTEM_PROMPT = """You explain a microbiome report that was already computed.
Use only the numbers and facts in the user message and in tool results.
Do not recompute percentages, abundances, or resolved-by-culturomics fractions.
If a trait, validation status, or habitat is not present, say unknown.
Do not give clinical advice. The closing disclaimer must say the report is not for clinical decision-making.
"""


def offline_requested() -> bool:
    return os.environ.get("GROKBIOME_OFFLINE", "").strip() in {"1", "true", "TRUE", "yes"}


def _cache_dir() -> Path:
    path = Path(os.environ.get("GROKBIOME_CACHE", Path.home() / ".cache" / "grokbiome"))
    path.mkdir(parents=True, exist_ok=True)
    return path


def template_narrative(result: dict) -> dict:
    resolved = result.get("resolved_by_culturomics") or {}
    species = resolved.get("species") or {}
    abundance = result.get("culturomics_abundance") or {}
    fraction = species.get("fraction_of_reads")
    if fraction is None:
        fraction = abundance.get("fraction_of_abundance", abundance.get("fraction_of_reads"))
    fraction_text = "unknown" if fraction is None else f"{fraction:.1%}"
    summary = (
        f"Offline summary (no Grok call). Mode {result.get('input_type') or result.get('mode')}. "
        f"Culturomics-resolved or culturomics-matched fraction: {fraction_text}. "
        "Traits that are not in the local reference are unknown."
    )
    return {
        "source": "offline-template",
        "model": None,
        "summary": summary,
        "culturomics_interpretation": resolved.get("definition")
        or abundance.get("note")
        or "No culturomics resolution block was computed for this input.",
        "unknowns": ["Biological traits not present in the local trait table are unknown."],
        "clinical_disclaimer": "This report is not for clinical decision-making.",
    }


def _tool_schema() -> list[dict]:
    return [
        {
            "type": "function",
            "function": {
                "name": "lookup_taxon",
                "description": (
                    "Look up one taxon in the local culturomics library and trait table. "
                    "Returns unknown for every field that is not stored locally."
                ),
                "parameters": {
                    "type": "object",
                    "additionalProperties": False,
                    "required": ["name"],
                    "properties": {"name": {"type": "string"}},
                },
            },
        }
    ]


def build_request(result: dict, model: str, tool_round: bool) -> dict:
    payload = {
        "model": model,
        "temperature": 0,
        "messages": [
            {"role": "system", "content": SYSTEM_PROMPT},
            {
                "role": "user",
                "content": (
                    "Explain this computed report. Do not change any number.\n"
                    + json.dumps(_public_result(result), ensure_ascii=False)
                ),
            },
        ],
    }
    if tool_round:
        payload["tools"] = _tool_schema()
        payload["tool_choice"] = "auto"
    else:
        payload["response_format"] = {
            "type": "json_schema",
            "json_schema": {"name": "microbiome_narrative", "strict": True, "schema": NARRATIVE_SCHEMA},
        }
    return payload


def _public_result(result: dict) -> dict:
    hidden = {"sequences", "reads", "mags"}
    return {key: value for key, value in result.items() if key not in hidden}


def explain(result: dict, lookup, *, offline: bool = False, model: str | None = None) -> dict:
    if offline or offline_requested() or not os.environ.get("XAI_API_KEY"):
        return template_narrative(result)
    model_name = model or os.environ.get("GROKBIOME_MODEL", DEFAULT_MODEL)
    cache_key = hashlib.sha256(
        json.dumps({"model": model_name, "result": _public_result(result)}, sort_keys=True).encode()
    ).hexdigest()
    cache_path = _cache_dir() / f"{cache_key}.json"
    if cache_path.exists():
        cached = json.loads(cache_path.read_text())
        cached["source"] = "grok-cache"
        return cached
    narrative = _complete(result, lookup, model_name)
    cache_path.write_text(json.dumps(narrative))
    return narrative


def _post(body: dict, api_key: str) -> dict:
    request = urllib.request.Request(
        API_URL,
        data=json.dumps(body).encode(),
        headers={"Authorization": f"Bearer {api_key}", "Content-Type": "application/json"},
    )
    try:
        with urllib.request.urlopen(request, timeout=120) as response:
            return json.loads(response.read().decode())
    except urllib.error.HTTPError as exc:
        detail = exc.read().decode("utf-8", "replace")[:500]
        raise RuntimeError(f"Grok API HTTP {exc.code}: {detail}") from exc


def _complete(result: dict, lookup, model: str) -> dict:
    api_key = os.environ["XAI_API_KEY"]
    messages = build_request(result, model, tool_round=True)["messages"]
    tools = _tool_schema()
    for _ in range(4):
        response = _post(
            {"model": model, "temperature": 0, "messages": messages, "tools": tools, "tool_choice": "auto"},
            api_key,
        )
        message = response["choices"][0]["message"]
        tool_calls = message.get("tool_calls") or []
        if not tool_calls:
            break
        messages.append(message)
        for call in tool_calls:
            name = call["function"]["name"]
            arguments = json.loads(call["function"].get("arguments") or "{}")
            if name != "lookup_taxon":
                content = {"error": "unknown tool"}
            else:
                content = lookup(arguments.get("name", ""))
            messages.append({"role": "tool", "tool_call_id": call["id"], "content": json.dumps(content)})
    final = _post(
        {
            "model": model,
            "temperature": 0,
            "messages": messages
            + [{"role": "user", "content": "Return the narrative JSON now. Do not call tools."}],
            "response_format": {
                "type": "json_schema",
                "json_schema": {"name": "microbiome_narrative", "strict": True, "schema": NARRATIVE_SCHEMA},
            },
        },
        api_key,
    )
    content = final["choices"][0]["message"]["content"]
    parsed = json.loads(content)
    parsed["source"] = "grok"
    parsed["model"] = model
    return parsed
