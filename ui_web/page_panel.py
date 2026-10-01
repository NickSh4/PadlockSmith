"""Panel page — paste gene symbols, fetch transcripts."""
from __future__ import annotations
import threading

from nicegui import ui

from core.pipeline import fetch_sequences_for_genes
from data.models import TranscriptSource

from .layout import page_shell, page_title, section_label, primary_button, secondary_button
from .state import state


def render():
    with page_shell("panel"):
        page_title("Gene panel",
                   "Paste gene symbols (one per line), then fetch transcripts.")

        section_label("Genes")
        gene_box = ui.textarea(placeholder="ACTB\nGAPDH\nKRAS\n…") \
            .props("outlined").classes("w-full") \
            .style("min-height: 220px")
        # Pre-populate from current state
        if state.gene_sequences:
            gene_box.set_value("\n".join(state.gene_sequences.keys()))

        with ui.row().classes("items-center w-full"):
            secondary_button("Load from file…", on_click=lambda: ui.notify(
                "Use drag-drop into the textarea, or paste from clipboard.",
                type="info"))
            ui.element("div").style("flex: 1")
            fetch_btn = primary_button("Fetch sequences")

        progress_bar = ui.linear_progress(value=0, show_value=False) \
            .props("indeterminate")
        progress_bar.set_visibility(False)

        summary = ui.label("").style(
            "font-size: 12px; color: var(--padlock-text-secondary)")

        # Retrieval failures get their own prominent panel — folding them
        # into "not found" would let a flaky connection silently produce
        # an incomplete probe panel.
        failure_box = ui.html("").classes("w-full")
        failure_box.set_visibility(False)

        def render_failures(failed: dict[str, str]) -> None:
            if not failed:
                failure_box.set_visibility(False)
                return
            rows = "".join(
                f'<div style="display:flex;gap:10px;padding:3px 0">'
                f'<span style="color:var(--padlock-warn);font-weight:500;'
                f'min-width:90px">{g}</span>'
                f'<span style="color:var(--padlock-text-secondary)">{r}</span>'
                f'</div>'
                for g, r in failed.items()
            )
            failure_box.set_content(
                f'<div class="padlock-card" style="border-color:var(--padlock-warn);'
                f'margin-top:12px">'
                f'  <div style="display:flex;align-items:center;gap:8px;'
                f'margin-bottom:8px">'
                f'    <span class="padlock-badge warn">RETRYABLE</span>'
                f'    <span style="font-size:13px;font-weight:500">'
                f'{len(failed)} gene(s) could not be retrieved</span>'
                f'  </div>'
                f'  <div style="font-size:12px;color:var(--padlock-text-secondary);'
                f'margin-bottom:8px">These are <b>not</b> confirmed absent — the '
                f'lookup failed. Re-run before ordering, or the panel will be '
                f'incomplete.</div>'
                f'  {rows}'
                f'</div>'
            )
            failure_box.set_visibility(True)

        def on_fetch():
            text = (gene_box.value or "").strip()
            if not text:
                ui.notify("Paste gene symbols first.", type="warning")
                return
            genes = [g.strip() for g in text.splitlines() if g.strip()]

            source = (state.project.transcript_source.value
                      if isinstance(state.project.transcript_source, TranscriptSource)
                      else state.project.transcript_source)

            fetch_btn.disable()
            progress_bar.set_visibility(True)
            failure_box.set_visibility(False)
            summary.set_text("Fetching…")
            result: dict = {"outcome": None, "err": None}

            def task():
                try:
                    result["outcome"] = fetch_sequences_for_genes(
                        gene_symbols=genes,
                        species=state.project.species,
                        transcript_source=source,
                        local_fasta_path=state.project.local_fasta_path or "",
                        on_progress=lambda msg: state.log_lines.append(msg),
                    )
                except Exception as e:  # noqa: BLE001
                    result["err"] = str(e)

            t = threading.Thread(target=task, daemon=True)
            t.start()

            def poll():
                if t.is_alive():
                    return
                poller.deactivate()
                progress_bar.set_visibility(False)
                fetch_btn.enable()

                if result["err"]:
                    summary.set_text(f"Error: {result['err']}")
                    return

                outcome = result["outcome"]
                state.gene_sequences = outcome.sequences
                state.genes_failed = outcome.failed
                state.genes_not_found = outcome.not_found

                total = len(outcome.found) + len(outcome.not_found) + len(outcome.failed)
                msg = f"{len(outcome.found)} / {total} genes resolved."
                if outcome.not_found:
                    msg += ("   Not found in source: "
                            + ", ".join(outcome.not_found[:8]))
                    if len(outcome.not_found) > 8:
                        msg += f" (+{len(outcome.not_found) - 8})"
                summary.set_text(msg)
                render_failures(outcome.failed)

                if outcome.found:
                    state.step_status["panel"] = "done"
                    self_next = outcome.failed
                    if self_next:
                        ui.notify(
                            f"{len(self_next)} gene(s) failed retrieval — "
                            f"retry before ordering", type="warning", timeout=8000)

            poller = ui.timer(0.3, poll)

        fetch_btn.on("click", on_fetch)

        ui.element("div").style("height: 24px")
        with ui.row().classes("w-full justify-between"):
            secondary_button("←  Back", on_click=lambda: ui.navigate.to("/setup"))
            primary_button("Next: Variants  →",
                           on_click=lambda: ui.navigate.to("/variants"))
