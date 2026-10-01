"""Setup page — protocol, species, transcript source, BLAST detection."""
from __future__ import annotations
from nicegui import ui

from data.models import (
    Protocol, TranscriptSource, SPECIES_REGISTRY, get_species_names,
    get_genome_build_for_species,
)
from qc.blast import blast_available

from .layout import page_shell, page_title, section_label, primary_button
from .state import state


PROTOCOL_INFO = {
    Protocol.KOD: (
        "KOD Ligase", "cDNA-HybISS",
        "Thermostable ligase. Single discriminatory rN at 3′ end. "
        "SNV / allele-specific detection. Ligation 45–55 °C. "
        "Order as Ultramer RNA Oligo.",
    ),
    Protocol.T4RNL2: (
        "T4 RNA Ligase 2", "dRNA-HybISS / HybRISS",
        "Chimeric probes with single terminating rN at 3′ end. ~3× KOD efficiency. "
        "SNV detection + improved sensitivity. Ligation 37 °C. "
        "Order as Ultramer RNA Oligo.",
    ),
    Protocol.SCRINSHOT: (
        "SplintR / PBCV-1", "SCRINSHOT",
        "Pure DNA probes. No rN. Specificity via high-Tm arms. "
        "Gene expression profiling (not SNV). Ligation 37 °C. "
        "Order as DNA Ultramer.",
    ),
}


def render():
    with page_shell("setup"):
        page_title("Project setup",
                   "Choose your ligation protocol, species, and sequence source.")

        # ── Protocol cards ──
        section_label("Ligation protocol")
        cards: dict[Protocol, ui.element] = {}

        def select_protocol(proto: Protocol):
            state.project.protocol = proto
            for p, c in cards.items():
                c.props(f'data-selected={"true" if p == proto else "false"}')

        for proto in Protocol:
            title, subtitle, desc = PROTOCOL_INFO[proto]
            current = (state.project.protocol if isinstance(state.project.protocol, Protocol)
                       else Protocol(state.project.protocol))
            selected = "true" if proto == current else "false"
            with ui.element("div") \
                    .classes("padlock-card protocol") \
                    .props(f'data-selected={selected}') \
                    .on("click", lambda _e, p=proto: select_protocol(p)) as card:
                cards[proto] = card
                with ui.row().classes("items-center w-full"):
                    ui.html(
                        f'<div style="display:flex;flex-direction:column;gap:4px;flex:1">'
                        f'  <div style="display:flex;align-items:center;gap:8px">'
                        f'    <span style="font-size:14px;font-weight:500;color:var(--padlock-text)">{title}</span>'
                        f'    <span style="font-size:11px;color:var(--padlock-accent)">{subtitle}</span>'
                        f'  </div>'
                        f'  <div style="font-size:12px;color:var(--padlock-text-secondary)">{desc}</div>'
                        f'</div>'
                    )

        # ── Species ──
        section_label("Species")
        species_options = []
        display_to_scientific = {}
        for name in get_species_names():
            info = SPECIES_REGISTRY[name]
            display_to_scientific[info.display_name] = name
            species_options.append(info.display_name)

        current_species = state.project.species
        current_display = next(
            (d for d, n in display_to_scientific.items() if n == current_species),
            current_species,
        )
        species_select = ui.select(species_options, value=current_display) \
            .props("outlined dense").style("min-width: 380px")

        genome_label = ui.html(
            f'<div style="font-size:11px;color:var(--padlock-text-secondary);'
            f'padding-top:4px">Genome build: {state.project.genome_build}</div>'
        )

        def on_species(e):
            scientific = display_to_scientific.get(e.value, e.value)
            state.project.species = scientific
            build = get_genome_build_for_species(scientific) or f"(unknown for {scientific})"
            state.project.genome_build = (
                build if not build.startswith("(") else state.project.genome_build)
            genome_label.set_content(
                f'<div style="font-size:11px;color:var(--padlock-text-secondary);'
                f'padding-top:4px">Genome build: {build}</div>')

        species_select.on("update:model-value", on_species)

        # ── Transcript source ──
        section_label("Transcript source")
        sources = [
            ("NCBI_RefSeq", "NCBI RefSeq  —  auto-fetch (internet)"),
            ("Ensembl",     "Ensembl REST  —  auto-fetch (internet)"),
            ("Local_FASTA", "Local FASTA  —  offline"),
        ]
        current_source = (state.project.transcript_source.value
                          if isinstance(state.project.transcript_source, TranscriptSource)
                          else state.project.transcript_source)
        source_radio = ui.radio({v: l for v, l in sources}, value=current_source) \
            .props("dense")

        fasta_row = ui.row().classes("items-center")
        fasta_row.set_visibility(current_source == "Local_FASTA")
        with fasta_row:
            fasta_input = ui.input("FASTA file", value=state.project.local_fasta_path or "") \
                .props("outlined dense").style("min-width: 280px")

        def on_source(e):
            state.project.transcript_source = TranscriptSource(e.value)
            fasta_row.set_visibility(e.value == "Local_FASTA")

        source_radio.on("update:model-value", on_source)
        fasta_input.on("blur",
                       lambda _e: setattr(state.project, "local_fasta_path", fasta_input.value))

        # ── BLAST ──
        section_label("Specificity check")
        blast_check = ui.checkbox("Enable BLAST specificity check", value=False)
        if blast_available():
            ui.html(
                '<div style="font-size:11px;color:var(--padlock-pass);padding-top:4px">'
                '✓  BLAST+ detected</div>')
        else:
            ui.html(
                '<div style="font-size:11px;color:var(--padlock-text-tertiary);padding-top:4px">'
                '—  BLAST+ not found · k-mer prefilter will be used</div>')

        # ── Nav ──
        ui.element("div").style("height: 24px")
        with ui.row().classes("w-full justify-end"):
            primary_button("Next: Panel  →", on_click=lambda: ui.navigate.to("/panel"))
