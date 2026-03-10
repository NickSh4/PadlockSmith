"""Step 1: Setup — protocol, species, transcript source (Apple Glass UI)."""
from __future__ import annotations
import tkinter as tk
import customtkinter as ctk
from ui_tk.theme import get_palette, FONTS
from ui_tk.widgets import GlassCard, GlassButton
from data.models import Protocol, TranscriptSource, SPECIES_REGISTRY, get_species_names, get_genome_build_for_species
from qc.blast import blast_available


PROTOCOL_INFO = {
    Protocol.KOD: (
        "KOD Ligase",
        "cDNA-HybISS",
        "Thermostable ligase. Single discriminatory rN at 3\u2032 end.\n"
        "SNV / allele-specific detection. Ligation 45\u201355\u00b0C.\n"
        "Order as Ultramer RNA Oligo.",
    ),
    Protocol.T4RNL2: (
        "T4 RNA Ligase 2",
        "dRNA-HybISS / HybRISS",
        "Chimeric probes with 2\u20133 rN at 3\u2032 end. ~3\u00d7 KOD efficiency.\n"
        "SNV detection + improved sensitivity. Ligation 37\u00b0C.\n"
        "Order as Ultramer RNA Oligo.",
    ),
    Protocol.SCRINSHOT: (
        "SplintR / PBCV-1",
        "SCRINSHOT",
        "Pure DNA probes. No rN. Specificity via high-Tm arms.\n"
        "Gene expression profiling (not SNV). Ligation 37\u00b0C.\n"
        "Order as DNA Ultramer.",
    ),
}


class SetupStep(ctk.CTkFrame):
    def __init__(self, parent, app):
        p = get_palette()
        super().__init__(parent, fg_color=p["bg"])
        self.app = app

        # Scrollable area
        scroll = ctk.CTkScrollableFrame(self, fg_color="transparent",
                                         corner_radius=0)
        scroll.pack(fill="both", expand=True, padx=28, pady=(20, 10))

        # ── Header ──
        ctk.CTkLabel(scroll, text="Project Setup",
                     font=FONTS["title"], text_color=p["text"],
                     anchor="w").pack(anchor="w", pady=(0, 4))
        ctk.CTkLabel(scroll, text="Choose your ligation protocol, species, and sequence source.",
                     font=FONTS["body"], text_color=p["text_secondary"],
                     anchor="w").pack(anchor="w", pady=(0, 20))

        # ── Protocol cards ──
        ctk.CTkLabel(scroll, text="LIGATION PROTOCOL",
                     font=FONTS["caption"], text_color=p["text_tertiary"],
                     anchor="w").pack(anchor="w", pady=(0, 8))

        self.protocol_var = tk.StringVar(
            value=self.app.project.protocol.value
            if isinstance(self.app.project.protocol, Protocol)
            else self.app.project.protocol
        )

        for proto in Protocol:
            title, subtitle, desc = PROTOCOL_INFO[proto]
            card = GlassCard(scroll)
            card.pack(fill="x", pady=4)

            row = ctk.CTkFrame(card, fg_color="transparent")
            row.pack(fill="x", padx=16, pady=12)

            rb = ctk.CTkRadioButton(
                row, text="", variable=self.protocol_var,
                value=proto.value, radiobutton_width=18, radiobutton_height=18,
                fg_color=p["accent"], border_color=p["glass_border"],
                command=self._on_protocol_change,
            )
            rb.pack(side="left", padx=(0, 12))

            info = ctk.CTkFrame(row, fg_color="transparent")
            info.pack(side="left", fill="x", expand=True)

            title_row = ctk.CTkFrame(info, fg_color="transparent")
            title_row.pack(anchor="w")
            ctk.CTkLabel(title_row, text=title,
                         font=FONTS["subheading"],
                         text_color=p["text"]).pack(side="left")
            ctk.CTkLabel(title_row, text=f"  {subtitle}",
                         font=FONTS["caption"],
                         text_color=p["accent"]).pack(side="left")

            ctk.CTkLabel(info, text=desc,
                         font=FONTS["caption"],
                         text_color=p["text_secondary"],
                         justify="left", wraplength=550).pack(anchor="w", pady=(4, 0))

        # ── Species ──
        ctk.CTkLabel(scroll, text="SPECIES",
                     font=FONTS["caption"], text_color=p["text_tertiary"],
                     anchor="w").pack(anchor="w", pady=(20, 8))

        # Build display values: "Scientific name  (Common name)"
        self._species_display_map = {}  # display_name → scientific_name
        self._species_reverse_map = {}  # scientific_name → display_name
        species_display_values = []
        for name in get_species_names():
            info = SPECIES_REGISTRY[name]
            display = info.display_name
            self._species_display_map[display] = name
            self._species_reverse_map[name] = display
            species_display_values.append(display)

        current_display = self._species_reverse_map.get(
            self.app.project.species,
            self.app.project.species,  # fallback for unknown species
        )
        self.species_var = tk.StringVar(value=current_display)
        species_combo = ctk.CTkComboBox(
            scroll, variable=self.species_var,
            values=species_display_values,
            fg_color=p["surface"], button_color=p["accent"],
            button_hover_color=p["accent_hover"],
            border_color=p["input_border"],
            text_color=p["text"], font=FONTS["body"],
            dropdown_font=FONTS["body"],
            corner_radius=10, width=380,
            command=self._on_species_change,
        )
        species_combo.pack(anchor="w")

        # Genome build label (auto-updates with species)
        self._genome_label_var = tk.StringVar(
            value=f"Genome build: {self.app.project.genome_build}"
        )
        self._genome_label = ctk.CTkLabel(
            scroll, textvariable=self._genome_label_var,
            font=FONTS["caption"], text_color=p["text_secondary"],
            anchor="w",
        )
        self._genome_label.pack(anchor="w", padx=4, pady=(4, 0))

        # ── Transcript source ──
        ctk.CTkLabel(scroll, text="TRANSCRIPT SOURCE",
                     font=FONTS["caption"], text_color=p["text_tertiary"],
                     anchor="w").pack(anchor="w", pady=(20, 8))

        self.source_var = tk.StringVar(
            value=self.app.project.transcript_source.value
            if isinstance(self.app.project.transcript_source, TranscriptSource)
            else self.app.project.transcript_source
        )

        sources = [
            ("NCBI_RefSeq", "NCBI RefSeq  —  auto-fetch (internet)"),
            ("Ensembl", "Ensembl REST  —  auto-fetch (internet)"),
            ("Local_FASTA", "Local FASTA  —  offline"),
        ]
        for val, label in sources:
            ctk.CTkRadioButton(
                scroll, text=label, variable=self.source_var,
                value=val, font=FONTS["body"],
                fg_color=p["accent"], text_color=p["text"],
                border_color=p["glass_border"],
                radiobutton_width=16, radiobutton_height=16,
                command=self._on_source_change,
            ).pack(anchor="w", padx=4, pady=3)

        # FASTA path (hidden unless local)
        self.fasta_frame = ctk.CTkFrame(scroll, fg_color="transparent")
        self.fasta_var = tk.StringVar(value=self.app.project.local_fasta_path)
        ctk.CTkLabel(self.fasta_frame, text="FASTA file:",
                     font=FONTS["caption"],
                     text_color=p["text_secondary"]).pack(side="left", padx=(0, 8))
        ctk.CTkEntry(self.fasta_frame, textvariable=self.fasta_var,
                     width=320, corner_radius=10,
                     fg_color=p["input_bg"],
                     border_color=p["input_border"],
                     text_color=p["text"]).pack(side="left", padx=(0, 8))
        GlassButton(self.fasta_frame, text="Browse...", accent=False,
                    command=self._browse_fasta, width=90).pack(side="left")

        if self.source_var.get() == "Local_FASTA":
            self.fasta_frame.pack(fill="x", padx=16, pady=6)

        # ── BLAST ──
        ctk.CTkLabel(scroll, text="SPECIFICITY CHECK",
                     font=FONTS["caption"], text_color=p["text_tertiary"],
                     anchor="w").pack(anchor="w", pady=(20, 8))

        self.blast_var = tk.BooleanVar(value=False)
        ctk.CTkCheckBox(
            scroll, text="Enable BLAST specificity check",
            variable=self.blast_var, font=FONTS["body"],
            fg_color=p["accent"], border_color=p["glass_border"],
            text_color=p["text"], corner_radius=6,
            checkbox_width=20, checkbox_height=20,
        ).pack(anchor="w", padx=4)

        if blast_available():
            ctk.CTkLabel(scroll,
                         text="\u2713  BLAST+ detected",
                         font=FONTS["caption"],
                         text_color=p["green"]).pack(anchor="w", padx=28, pady=(4, 0))
        else:
            ctk.CTkLabel(scroll,
                         text="\u2014  BLAST+ not found — k-mer prefilter will be used",
                         font=FONTS["caption"],
                         text_color=p["text_tertiary"]).pack(anchor="w", padx=28, pady=(4, 0))

        # ── Next button ──
        nav = ctk.CTkFrame(self, fg_color="transparent")
        nav.pack(fill="x", padx=28, pady=(4, 20))
        GlassButton(nav, text="Next: Gene List  \u2192",
                    command=self._go_next, width=180).pack(side="right")

    # ── Callbacks ──

    def _on_protocol_change(self):
        self.app.project.protocol = Protocol(self.protocol_var.get())

    def _on_species_change(self, value=None):
        display_val = self.species_var.get()
        # Resolve display name → scientific name; allow raw scientific names too
        scientific = self._species_display_map.get(display_val, display_val)
        self.app.project.species = scientific

        # Auto-update genome build from registry
        build = get_genome_build_for_species(scientific)
        if build:
            self.app.project.genome_build = build
            self._genome_label_var.set(f"Genome build: {build}")
        else:
            self._genome_label_var.set(f"Genome build: (unknown for {scientific})")

    def _on_source_change(self):
        val = self.source_var.get()
        self.app.project.transcript_source = TranscriptSource(val)
        if val == "Local_FASTA":
            self.fasta_frame.pack(fill="x", padx=16, pady=6)
        else:
            self.fasta_frame.pack_forget()

    def _browse_fasta(self):
        from tkinter import filedialog
        path = filedialog.askopenfilename(
            title="Select FASTA file",
            filetypes=[("FASTA files", "*.fa *.fasta *.fna"), ("All files", "*.*")]
        )
        if path:
            self.fasta_var.set(path)
            self.app.project.local_fasta_path = path

    def _go_next(self):
        self.app.project.protocol = Protocol(self.protocol_var.get())
        # Resolve display name → scientific name
        display_val = self.species_var.get()
        self.app.project.species = self._species_display_map.get(display_val, display_val)
        self.app.project.transcript_source = TranscriptSource(self.source_var.get())
        self.app.project.local_fasta_path = self.fasta_var.get()
        self.app.mark_step_done("setup")
        self.app.go_next()
