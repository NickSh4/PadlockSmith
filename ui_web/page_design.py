"""Design page — runs the pipeline, streams logs, hands off to Results."""
from __future__ import annotations
from nicegui import ui

from data.models import Protocol, TranscriptSource
from core.restraints import load_all_presets, build_active

from .layout import page_shell, page_title, primary_button, secondary_button
from .state import state
from .worker import runner


def render():
    with page_shell("design"):
        page_title("Design",
                   "Runs sequence fetch → consensus regions → k-mer → "
                   "designer → greedy selection → BLAST QC → assembly.")

        with ui.row().classes("items-center w-full"):
            run_btn = primary_button("▶  Design probes")
            cancel_btn = secondary_button("Cancel")
            cancel_btn.disable()
            ui.element("div").style("flex: 1")

        progress_bar = ui.linear_progress(value=0, show_value=False) \
            .props("indeterminate")
        progress_bar.set_visibility(False)

        ui.element("div").style("height: 8px")
        log_box = ui.html('<div class="padlock-log"></div>') \
            .classes("w-full")

        # ── Render log periodically from state.log_lines ──
        def refresh_log():
            content = "\n".join(state.log_lines[-500:])
            log_box.set_content(
                f'<div class="padlock-log">{escape(content)}</div>')
            if not runner.is_running and run_btn.props.get("loading"):
                # one-shot when run finishes
                run_btn.props(remove="loading")
                run_btn.enable()
                cancel_btn.disable()
                progress_bar.set_visibility(False)

        refresher = ui.timer(0.4, refresh_log, active=False)

        def on_run():
            if not state.gene_sequences:
                ui.notify("No sequences. Go back to Panel and fetch first.",
                          type="warning")
                return

            # Build active restraints if Params page didn't
            if state.active is None:
                presets = load_all_presets()
                preset = presets.get(state.preset_id)
                state.active = build_active(preset, state.param_overrides)

            proto = state.project.protocol
            if isinstance(proto, str):
                proto = Protocol(proto)
            source = (state.project.transcript_source.value
                      if isinstance(state.project.transcript_source, TranscriptSource)
                      else state.project.transcript_source)

            common = dict(
                active=state.active,
                protocol=proto,
                species=state.project.species,
                anchor_name="Anchor1",
                transcript_source=source,
                local_fasta_path=state.project.local_fasta_path or "",
                isoform_sequences=state.gene_sequences,
                run_blast=False,
                genome_build=state.project.genome_build,
            )

            # Variant mode designs allele-discriminating probes instead of
            # tiling the transcript.
            variant_mode = bool(state.variant_mode and state.variants)
            if variant_mode:
                kwargs = dict(common, variants=state.variants)
            else:
                kwargs = dict(common,
                              gene_symbols=list(state.gene_sequences.keys()))

            state.log_lines = []
            mode_label = ("allele-specific" if variant_mode else "tiling")
            state.log_lines.append(
                f"Starting {mode_label} pipeline · {proto.value} · "
                f"{len(state.gene_sequences)} gene(s)"
                + (f" · {len(state.variants)} variant(s)" if variant_mode else ""))

            run_btn.disable()
            run_btn.props("loading")
            cancel_btn.enable()
            progress_bar.set_visibility(True)
            refresher.activate()

            def on_done(result):
                state.step_status["design"] = "done"
                state.genes_failed = dict(getattr(result, "genes_failed", {}))
                n = len(result.candidates)
                if getattr(result, "has_retryable_failures", False):
                    ui.notify(
                        f"{n} probes — but {len(result.genes_failed)} gene(s) "
                        f"failed retrieval and are missing from this panel",
                        type="warning", timeout=10000)
                else:
                    ui.notify(f"Done · {n} probes", type="positive")

            def on_failed(err):
                ui.notify(f"Pipeline failed: {err}", type="negative")

            runner.run(kwargs=kwargs, variant_mode=variant_mode,
                       on_done=on_done, on_failed=on_failed)

        def on_cancel():
            runner.cancel()
            state.log_lines.append("Cancellation requested…")

        run_btn.on("click", on_run)
        cancel_btn.on("click", on_cancel)

        ui.element("div").style("height: 24px")
        with ui.row().classes("w-full justify-between"):
            secondary_button("←  Back", on_click=lambda: ui.navigate.to("/params"))
            primary_button("View results  →",
                           on_click=lambda: ui.navigate.to("/results"))


def escape(s: str) -> str:
    """Minimal HTML-escape for log text."""
    return (s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;"))
