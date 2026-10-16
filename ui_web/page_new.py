"""New design — name the panel and fix each panel's protocol. Inputs come next, on the project page."""
from __future__ import annotations

from nicegui import ui

from data import project_store as store
from data.models import SPECIES_REGISTRY, get_species_names

from .layout import page_shell, title, label, primary

PROTOCOLS = {
    "KOD": ("KOD ligase", "cDNA-HybISS · allele-specific rN"),
    "T4RNL2": ("T4 RNA ligase 2", "dRNA-HybISS · chimeric rN, ~3× KOD efficiency"),
    "SCRINSHOT": ("SplintR / PBCV-1", "SCRINSHOT · DNA probes, no rN"),
}
# KOD is the mutation-detection ligase; SCRINSHOT has no rN, so it cannot discriminate alleles.
PANELS = {
    "expression": ("Expression panel", "which cells express these genes", ["T4RNL2", "SCRINSHOT"]),
    "mutation": ("Mutation panel", "which cells carry these alleles", ["KOD", "T4RNL2"]),
}
SOURCES = {"NCBI_RefSeq": "NCBI RefSeq (internet)", "Ensembl": "Ensembl (internet)",
           "Local_FASTA": "Local FASTA (offline)"}


def render():
    chosen: dict[str, str] = {"expression": "T4RNL2"}
    with page_shell("/new"):
        title("New design", "The protocol is fixed here; genes and mutations are added on the next page.")

        label("Panel name")
        name = ui.input(placeholder="Cortex layer markers").props("outlined dense").style("width: 420px")

        for panel, (heading, hint, protos) in PANELS.items():
            label(f"{heading} — {hint}")
            cards = {}
            with ui.row().style("gap: 8px"):
                for proto in protos:
                    head, sub = PROTOCOLS[proto]
                    card = ui.element("div").classes("pl-choice").style("width: 260px")
                    with card:
                        ui.html(f'<div style="font-weight:500">{head}</div>'
                                f'<div class="pl-meta">{sub}</div>')
                    cards[proto] = card

            def pick(proto, panel=panel, cards=cards):
                # Clicking the chosen protocol again skips this panel.
                chosen.pop(panel) if chosen.get(panel) == proto else chosen.update({panel: proto})
                for p, c in cards.items():
                    c.props(f'data-selected={"true" if chosen.get(panel) == p else "false"}')
            for proto, card in cards.items():
                card.on("click", lambda _e, p=proto, f=pick: f(p))
                card.props(f'data-selected={"true" if chosen.get(panel) == proto else "false"}')
        ui.html('<div class="pl-meta" style="margin-top:4px">Click a chosen protocol again to skip that panel.</div>')

        label("Species")
        species = ui.select({n: SPECIES_REGISTRY[n].display_name for n in get_species_names()},
                            value="Homo sapiens").props("outlined dense").style("width: 420px")
        label("Transcript source")
        source = ui.radio(SOURCES, value="NCBI_RefSeq").props("dense inline")
        fasta = ui.input("FASTA file path").props("outlined dense").style("width: 420px")
        fasta.bind_visibility_from(source, "value", value="Local_FASTA")

        def create():
            if not (name.value or "").strip():
                ui.notify("Enter a panel name", type="warning")
                return
            if not chosen:
                ui.notify("Choose a protocol for at least one panel", type="warning")
                return
            if source.value == "Local_FASTA" and not (fasta.value or "").strip():
                ui.notify("Enter the FASTA file path", type="warning")
                return
            slug = store.new_project(name.value.strip(), dict(chosen), species=species.value,
                                     source=source.value, fasta_path=(fasta.value or "").strip())
            ui.navigate.to(f"/project/{slug}")

        ui.element("div").style("height: 16px")
        primary("Create panel", on_click=create)
