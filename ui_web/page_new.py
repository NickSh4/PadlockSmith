"""New panel — name the panel and fix each panel's protocol. Inputs come next, on the project page."""

from __future__ import annotations

from nicegui import ui

from data import project_store as store
from data.models import SPECIES_REGISTRY, get_species_names

from .layout import label, page_shell, primary, title

PROTOCOLS = {
    "KOD": ("KOD ligase", "Direct RNA (KODFISH) · allele-specific 3′ rN"),
    "T4RNL2": ("T4 RNA ligase 2", "dRNA-HybISS · single 3′ rN"),
    "SCRINSHOT": ("SplintR / PBCV-1", "SCRINSHOT · DNA probes, no rN"),
}
# Only KOD discriminates at the ligation site: T4RNL2 ligates across a mismatch, SCRINSHOT has no rN.
PANELS = {
    "expression": (
        "Expression panel",
        "which cells express these genes",
        ["T4RNL2", "KOD", "SCRINSHOT"],
    ),
    "mutation": ("Mutation panel", "which cells carry these alleles", ["KOD"]),
    "genotyping": ("Genotyping panel", "which species each cell comes from", ["KOD"]),
}
SOURCES = {
    "NCBI_RefSeq": "NCBI RefSeq (internet)",
    "Ensembl": "Ensembl (internet)",
    "Local_FASTA": "Local FASTA (offline)",
}


def mark(card, selected: bool) -> None:
    card.props(f"data-selected={str(selected).lower()} aria-checked={str(selected).lower()}")


def render():
    chosen: dict[str, str] = {"expression": "T4RNL2"}
    with page_shell("/new"):
        title(
            "New panel",
            "The protocol is fixed here; genes and mutations are added on the next page.",
        )

        label("Panel name")
        name = (
            ui.input(placeholder="Cortex layer markers")
            .props("outlined dense")
            .style("width: 420px")
        )

        for panel, (heading, hint, protos) in PANELS.items():
            label(f"{heading}: {hint}")
            cards = {}
            with ui.row().props(f'role=radiogroup aria-label="{heading}"').style("gap: 8px"):
                for proto in protos:
                    head, sub = PROTOCOLS[proto]
                    card = (
                        ui.element("div")
                        .classes("pl-choice")
                        .props(f'tabindex=0 role=radio aria-label="{head}"')
                        .style("width: 260px")
                    )
                    with card:
                        ui.html(
                            f'<div style="font-weight:500">{head}</div>'
                            f'<div class="pl-meta">{sub}</div>'
                        )
                    cards[proto] = card
                if panel == "genotyping":
                    ui.html(
                        '<div class="pl-choice" style="width:260px;cursor:default;opacity:.6">'
                        '<div style="font-weight:500">cDNA-ISS (RT step)</div>'
                        '<div class="pl-meta">Coming once its SOP is added. T4RNL2 and SCRINSHOT '
                        "can't tell species apart.</div></div>"
                    )

            def pick(proto, panel=panel, cards=cards):
                # Clicking the chosen protocol again skips this panel.
                chosen.pop(panel) if chosen.get(panel) == proto else chosen.update({panel: proto})
                for p, c in cards.items():
                    mark(c, chosen.get(panel) == p)
                show_species_b()

            for proto, card in cards.items():
                for event in ("click", "keydown.enter.prevent", "keydown.space.prevent"):
                    card.on(event, lambda _e, p=proto, f=pick: f(p))
                mark(card, chosen.get(panel) == proto)
        ui.html(
            '<div class="pl-meta" style="margin-top:4px">Click a chosen protocol again to skip that panel.</div>'
        )

        species_names = {n: SPECIES_REGISTRY[n].display_name for n in get_species_names()}
        species_label = ui.html('<div class="pl-label">Species</div>')
        with ui.row().classes("items-center").style("gap: 8px"):
            species = (
                ui.select(species_names, value="Homo sapiens")
                .props("outlined dense")
                .style("width: 300px")
            )
            vs = ui.label("vs").classes("pl-sub")
            species_b = (
                ui.select(species_names, value="Mus musculus")
                .props("outlined dense")
                .style("width: 300px")
            )
        label("Transcript source")
        source = ui.radio(SOURCES, value="NCBI_RefSeq").props("dense inline")
        fasta = ui.input("FASTA file path").props("outlined dense").style("width: 420px")
        fasta.bind_visibility_from(source, "value", value="Local_FASTA")
        fasta_b = (
            ui.input("FASTA file path, species B").props("outlined dense").style("width: 420px")
        )

        def show_species_b(_e=None):
            geno = "genotyping" in chosen
            for el in (vs, species_b):
                el.set_visibility(geno)
            fasta_b.set_visibility(geno and source.value == "Local_FASTA")
            species_label.set_content(
                f'<div class="pl-label">{"Species A and B" if geno else "Species"}</div>'
            )

        source.on_value_change(show_species_b)
        show_species_b()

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
            geno = "genotyping" in chosen
            try:
                slug = store.new_project(
                    name.value.strip(),
                    dict(chosen),
                    species=species.value,
                    source=source.value,
                    fasta_path=(fasta.value or "").strip(),
                    species_b=species_b.value if geno else "",
                    fasta_path_b=(fasta_b.value or "").strip() if geno else "",
                )
            except ValueError as e:  # e.g. the same species picked twice
                ui.notify(str(e), type="warning")
                return
            ui.navigate.to(f"/project/{slug}")

        ui.element("div").style("height: 16px")
        primary("Create panel", on_click=create)
