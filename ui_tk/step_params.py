"""Step 3: Parameters — editable design constraints (Apple Glass UI)."""
from __future__ import annotations
import tkinter as tk
import customtkinter as ctk
from ui_tk.theme import get_palette, FONTS
from ui_tk.widgets import GlassCard, GlassButton
from data.models import Protocol, RestraintsProfile, ScoringWeights
from core.restraints import build_active, presets_for_protocol


class ParamsStep(ctk.CTkFrame):
    def __init__(self, parent, app):
        p = get_palette()
        super().__init__(parent, fg_color=p["bg"])
        self.app = app
        self._vars = {}

        # Header
        header = ctk.CTkFrame(self, fg_color="transparent")
        header.pack(fill="x", padx=28, pady=(20, 0))

        ctk.CTkLabel(header, text="Design Parameters",
                     font=FONTS["title"], text_color=p["text"],
                     anchor="w").pack(anchor="w")
        ctk.CTkLabel(header, text="SOP defaults pre-loaded. Adjust for advanced workflows.",
                     font=FONTS["body"], text_color=p["text_secondary"],
                     anchor="w").pack(anchor="w", pady=(4, 12))

        # ── Scrollable area ──
        scroll = ctk.CTkScrollableFrame(self, fg_color="transparent",
                                         corner_radius=0)
        scroll.pack(fill="both", expand=True, padx=28)
        self._scroll = scroll

        self._build_sections()

        # Hash
        self.hash_var = tk.StringVar(value="")
        ctk.CTkLabel(self, textvariable=self.hash_var,
                     font=FONTS["caption"], text_color=p["text_tertiary"],
                     anchor="w").pack(anchor="w", padx=28, pady=4)

        # ── Nav ──
        nav = ctk.CTkFrame(self, fg_color="transparent")
        nav.pack(fill="x", padx=28, pady=(4, 20))

        GlassButton(nav, text="\u2190  Back", accent=False,
                    command=self.app.go_prev, width=90).pack(side="left")
        GlassButton(nav, text="Reset Defaults", accent=False,
                    command=self._reset_defaults, width=130).pack(side="left", padx=12)
        GlassButton(nav, text="Next: Design  \u2192",
                    command=self._go_next, width=160).pack(side="right")

    def _build_sections(self):
        self._section("Arm Geometry", [
            ("arm_length_min", "Min arm length (nt)", 7, 30, 1),
            ("arm_length_max", "Max arm length (nt)", 7, 30, 1),
            ("arm_length_delta_max", "Max arm \u0394 length (nt)", 0, 10, 1),
        ])
        self._section("Thermodynamics", [
            ("tm_min", "Min Tm (\u00b0C)", 40.0, 90.0, 0.5),
            ("tm_max", "Max Tm (\u00b0C)", 40.0, 90.0, 0.5),
            ("tm_delta_max", "Max \u0394Tm (\u00b0C)", 0.0, 20.0, 0.5),
        ])
        self._section("Composition", [
            ("gc_min", "Min GC fraction", 0.0, 1.0, 0.01),
            ("gc_max", "Max GC fraction", 0.0, 1.0, 0.01),
            ("homopolymer_max", "Max homopolymer run", 2, 10, 1),
        ])
        self._section("Specificity (k-mer)", [
            ("kmer_size", "K-mer size", 8, 25, 1),
            ("kmer_max_hits", "Max off-target k-mer hits", 0, 20, 1),
        ])
        self._section("Selection", [
            ("top_n_per_gene", "Top N probes per gene", 1, 50, 1),
            ("max_candidates_per_target", "Max candidates to evaluate", 50, 1000, 50),
        ])
        self._build_weights_section()

    def _section(self, title: str, fields: list):
        p = get_palette()
        card = GlassCard(self._scroll, title=title)
        card.pack(fill="x", pady=6)

        for key, label, from_, to, inc in fields:
            row = ctk.CTkFrame(card, fg_color="transparent")
            row.pack(fill="x", padx=16, pady=4)

            ctk.CTkLabel(row, text=label, font=FONTS["body"],
                         text_color=p["text"], width=240,
                         anchor="w").pack(side="left")

            if isinstance(from_, float):
                var = tk.DoubleVar(value=0.0)
            else:
                var = tk.IntVar(value=0)

            entry = ctk.CTkEntry(row, textvariable=var, width=90,
                                  corner_radius=8,
                                  fg_color=p["input_bg"],
                                  border_color=p["input_border"],
                                  text_color=p["text"],
                                  font=FONTS["mono"])
            entry.pack(side="left", padx=8)
            self._vars[key] = var

    def _build_weights_section(self):
        p = get_palette()
        card = GlassCard(self._scroll, title="Scoring Weights")
        card.pack(fill="x", pady=6)

        weight_fields = [
            ("w_tm_balance", "Tm balance"),
            ("w_gc_content", "GC content"),
            ("w_junction_quality", "Junction quality"),
            ("w_specificity", "Specificity"),
            ("w_structure", "Structure"),
        ]

        self.weight_sum_var = tk.StringVar(value="Sum: 1.00")

        for key, label in weight_fields:
            row = ctk.CTkFrame(card, fg_color="transparent")
            row.pack(fill="x", padx=16, pady=4)

            ctk.CTkLabel(row, text=label, font=FONTS["body"],
                         text_color=p["text"], width=160,
                         anchor="w").pack(side="left")

            var = tk.DoubleVar(value=0.2)
            slider = ctk.CTkSlider(row, from_=0.0, to=1.0, variable=var,
                                    number_of_steps=50,
                                    fg_color=p["surface"],
                                    progress_color=p["accent"],
                                    button_color=p["accent"],
                                    button_hover_color=p["accent_hover"],
                                    width=200,
                                    command=lambda _: self._update_weight_sum())
            slider.pack(side="left", padx=8)

            val_lbl = ctk.CTkLabel(row, text="0.20", font=FONTS["mono"],
                                    text_color=p["text_secondary"], width=50)
            val_lbl.pack(side="left")
            var.trace_add("write", lambda *a, v=var, l=val_lbl: l.configure(text=f"{v.get():.2f}"))
            self._vars[key] = var

        ctk.CTkLabel(card, textvariable=self.weight_sum_var,
                     font=FONTS["caption"], text_color=p["text_tertiary"],
                     anchor="e").pack(anchor="e", padx=16, pady=(4, 12))

    def _update_weight_sum(self):
        total = sum(self._vars[k].get() for k in [
            "w_tm_balance", "w_gc_content", "w_junction_quality",
            "w_specificity", "w_structure"
        ])
        self.weight_sum_var.set(f"Sum: {total:.2f}")

    def _load_profile(self) -> RestraintsProfile:
        proto = self.app.project.protocol
        if not isinstance(proto, Protocol):
            proto = Protocol(proto)
        proto_presets = presets_for_protocol(proto)
        if proto_presets:
            return list(proto_presets.values())[0]
        return RestraintsProfile(protocol=proto)

    def _apply_profile(self, profile: RestraintsProfile):
        field_map = {
            "arm_length_min": profile.arm_length_min,
            "arm_length_max": profile.arm_length_max,
            "arm_length_delta_max": profile.arm_length_delta_max,
            "tm_min": profile.tm_min,
            "tm_max": profile.tm_max,
            "tm_delta_max": profile.tm_delta_max,
            "gc_min": profile.gc_min,
            "gc_max": profile.gc_max,
            "homopolymer_max": profile.homopolymer_max,
            "kmer_size": profile.kmer_size,
            "kmer_max_hits": profile.kmer_max_hits,
            "top_n_per_gene": profile.top_n_per_gene,
            "max_candidates_per_target": profile.max_candidates_per_target,
        }
        for key, val in field_map.items():
            if key in self._vars:
                self._vars[key].set(val)

        w = profile.weights
        self._vars.get("w_tm_balance", tk.DoubleVar()).set(w.tm_balance)
        self._vars.get("w_gc_content", tk.DoubleVar()).set(w.gc_content)
        self._vars.get("w_junction_quality", tk.DoubleVar()).set(w.junction_quality)
        self._vars.get("w_specificity", tk.DoubleVar()).set(w.specificity)
        self._vars.get("w_structure", tk.DoubleVar()).set(w.structure)

        self._update_weight_sum()
        self.hash_var.set(f"Restraints hash: {profile.compute_hash()[:16]}...")

    def _reset_defaults(self):
        profile = self._load_profile()
        self._apply_profile(profile)

    def get_active_restraints(self):
        profile = self._load_profile()
        overrides = {}
        field_map = {
            "arm_length_min": int, "arm_length_max": int,
            "arm_length_delta_max": int,
            "tm_min": float, "tm_max": float, "tm_delta_max": float,
            "gc_min": float, "gc_max": float, "homopolymer_max": int,
            "kmer_size": int, "kmer_max_hits": int,
            "top_n_per_gene": int, "max_candidates_per_target": int,
        }
        for key, cast in field_map.items():
            if key in self._vars:
                try:
                    val = cast(self._vars[key].get())
                    if val != getattr(profile, key):
                        overrides[key] = val
                except (ValueError, tk.TclError):
                    pass
        try:
            weights = ScoringWeights(
                tm_balance=self._vars["w_tm_balance"].get(),
                gc_content=self._vars["w_gc_content"].get(),
                junction_quality=self._vars["w_junction_quality"].get(),
                specificity=self._vars["w_specificity"].get(),
                structure=self._vars["w_structure"].get(),
            )
            if weights != profile.weights:
                overrides["weights"] = weights
        except (KeyError, tk.TclError):
            pass

        from data.models import ActiveRestraints
        return ActiveRestraints(base=profile, overrides=overrides)

    def _go_next(self):
        self.app.mark_step_done("params")
        self.app.go_next()

    def on_show(self):
        profile = self._load_profile()
        self._apply_profile(profile)
