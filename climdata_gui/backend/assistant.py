"""Climate-Assistant (LLM) backend for the GUI's Assistant tab.

Wraps :class:`climdata.LLM.ClimateAssistant` so the GUI can ask a
natural-language climate question about the area selected on the map and get
back a JSON-safe payload (narrative, plan, statistics, provenance, per-stage
timings) for the web frontend.

The LLM client is OpenAI-compatible and talks to SAIA (Academic Cloud) by
default. The API key comes from the Assistant form or, if that is left blank,
from the ``SAIA_API_KEY`` / ``OPENAI_API_KEY`` environment variables. The key is
never logged or written to disk.
"""

from __future__ import annotations

import json
import logging
import os
from typing import Any, Callable, Dict, List, Optional

LogFn = Callable[[str], None]

# Preferred default models, best first. Which models a SAIA key may use
# changes over time (climdata.LLM's DEFAULT_MODEL, openai-gpt-oss-120b, is
# refused with 403 for current keys), so the default is the first of these the
# live /models endpoint actually offers. All tested to plan + narrate with a
# grounded result on 2026-12-10; qwen3-30b-a3b is by far the fastest (~4 s).
PREFERRED_MODELS = [
    "qwen3-30b-a3b-instruct-2507",
    "mistral-large-4-1t-a52b",
    "qwen3.5-397b-a17b",
]


def _env_key() -> bool:
    return bool(os.environ.get("SAIA_API_KEY") or os.environ.get("OPENAI_API_KEY"))


def _base_url() -> str:
    return os.environ.get("SAIA_BASE_URL", "https://chat-ai.academiccloud.de/v1")


def assistant_info(fetch: bool = False, timeout: float = 8.0) -> Dict[str, Any]:
    """Model list and key status for the Assistant tab.

    Args:
        fetch: Query the live ``/models`` endpoint (network; call it off the
            GUI thread). Without it, or when the query fails, the preferred
            list is offered as-is.
        timeout: Seconds to wait for ``/models``.
    """
    models: List[str] = list(PREFERRED_MODELS)
    live = False
    note = ""
    if fetch and _env_key():
        try:
            from climdata.LLM import build_client
            client = build_client().with_options(timeout=timeout, max_retries=0)
            available = sorted(m.id for m in client.models.list().data)
            preferred = [m for m in PREFERRED_MODELS if m in available]
            models = preferred + [m for m in available if m not in preferred]
            live = True
        except Exception as exc:  # noqa: BLE001 — fall back to the static list
            note = f"Could not list models ({type(exc).__name__}: {str(exc)[:160]})."
    return {
        "models": models,
        "default_model": models[0] if models else "",
        "live": live,
        "note": note,
        "env_key": _env_key(),
        "base_url": _base_url(),
    }


def aoi_sentence(lat: Optional[float], lon: Optional[float],
                 box: Optional[Dict[str, float]]) -> str:
    """Describe the map AOI in the exact form the planner accepts.

    The planner refuses to geocode or infer coordinates, so the selection has
    to appear verbatim in the request text.
    """
    if box:
        return ("Use the extent lat_min={lat_min:.4f}, lat_max={lat_max:.4f}, "
                "lon_min={lon_min:.4f}, lon_max={lon_max:.4f}.").format(**box)
    if lat is not None and lon is not None:
        return f"Location: lat={lat:.4f}, lon={lon:.4f}."
    return ""


class _LogRelay(logging.Handler):
    """Forward the orchestrator's log records to the GUI log panel."""

    def __init__(self, log: LogFn) -> None:
        super().__init__(level=logging.INFO)
        self._log = log
        self.setFormatter(logging.Formatter("  [assistant] %(message)s"))

    def emit(self, record: logging.LogRecord) -> None:
        try:
            if not record.getMessage().strip("=- "):
                return                      # skip the orchestrator's ==== rulers
            self._log(self.format(record))
        except Exception:  # noqa: BLE001 — logging must never break the run
            pass


def _jsonable(value: Any) -> Any:
    """Round-trip through JSON so numpy scalars, enums, dates etc. survive."""
    return json.loads(json.dumps(value, default=str))


def run_assistant(
    question: str,
    *,
    lat: Optional[float] = None,
    lon: Optional[float] = None,
    box: Optional[Dict[str, float]] = None,
    use_aoi: bool = True,
    api_key: Optional[str] = None,
    model: Optional[str] = None,
    synthetic: bool = False,
    data_dir: Optional[str] = None,
    log: LogFn = print,
) -> Dict[str, Any]:
    """Run the Planner → Execution → ClimData → Analytics → Narrator pipeline.

    Args:
        question: The natural-language climate question.
        lat, lon, box: The map AOI (point or extent).
        use_aoi: Append the map AOI to the question.
        api_key: SAIA/OpenAI-compatible key; falls back to the environment.
        model: LLM used for both planner and narrator.
        synthetic: Use deterministic synthetic data instead of a real
            extraction (offline demo; the numbers are not real).
        data_dir: Extraction data directory for the real provider.
        log: Progress callback.

    Returns:
        A JSON-safe dict for ``setAssistantResult`` in the web frontend.
    """
    from climdata.LLM import (
        ClimateAssistant,
        RealClimDataProvider,
        SyntheticProvider,
        build_client,
    )

    question = (question or "").strip()
    if not question:
        raise ValueError("Type a question first.")

    request = question
    aoi_text = aoi_sentence(lat, lon, box) if use_aoi else ""
    if aoi_text:
        request = f"{question}\n\n{aoi_text}"

    try:
        client = build_client(api_key=(api_key or "").strip() or None)
    except RuntimeError as exc:
        raise RuntimeError(
            "No LLM API key: paste a SAIA (Academic Cloud) key into the "
            "Assistant tab, or set SAIA_API_KEY before starting climdata.") from exc

    if synthetic:
        provider = SyntheticProvider()
    else:
        extra = [f"data_dir={data_dir}"] if data_dir else []
        provider = RealClimDataProvider(extra_overrides=extra)

    assistant = ClimateAssistant(llm_client=client, provider=provider,
                                 model=(model or "").strip() or None)

    orch_log = logging.getLogger("climdata.orchestrator")
    relay = _LogRelay(log)
    orch_log.addHandler(relay)
    try:
        log(f"Model: {assistant.planner_model} · data: "
            f"{'synthetic (demo)' if synthetic else 'real extraction'}")
        result = assistant.run(request)
    finally:
        orch_log.removeHandler(relay)

    stages: List[Dict[str, Any]] = [
        {
            "name": s.name,
            "status": getattr(s.status, "value", str(s.status)),
            "seconds": s.seconds,
            "error": s.error,
        }
        for s in result.stages
    ]
    return _jsonable({
        "request": result.request,
        "status": result.status,
        "narrative": result.narrative,
        "clarification": result.clarification,
        "plan": result.plan,
        "execution": result.execution,
        "summary": result.summary,
        "provenance": result.provenance,
        "stages": stages,
        "synthetic": synthetic,
        "model": assistant.planner_model,
    })
