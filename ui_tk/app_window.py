"""Main application window — Apple Glass UI with sidebar stepper."""
from __future__ import annotations
import sys
from pathlib import Path
import customtkinter as ctk
from tkinter import filedialog, messagebox
from ui_tk.theme import apply_theme, get_palette, set_palette, FONTS
from ui_tk.widgets import SidebarButton
from data.models import ProjectData, Protocol
from data.project_io import save_project, load_project


STEPS = [
    ("setup",    "Setup",       "\U0001f9ea"),   # 🧪
    ("genes",    "Gene List",   "\U0001f9ec"),   # 🧬
    ("variants", "Variants",    "\U0001f9ec"),   # 🧬 (allele-specific)
    ("params",   "Parameters",  "\u2699\ufe0f"), # ⚙️
    ("design",   "Design",      "\u25b6\ufe0f"), # ▶️
    ("results",  "Results",     "\U0001f4ca"),   # 📊
    ("export",   "Export",      "\U0001f4e6"),   # 📦
]

_IS_MAC = sys.platform == "darwin"


class AppWindow(ctk.CTk):
    """Main Padlock Probe Designer window with Apple Glass aesthetic."""

    def __init__(self):
        super().__init__()

        self.title("Padlock Probe Designer")
        self.geometry("1280x820")
        self.minsize(960, 640)

        # State
        self.project = ProjectData()
        self._current_step = 0
        self._step_status = {key: "pending" for key, _, _ in STEPS}
        self._theme_mode = "dark"
        self._project_path: str | None = None
        self.project_dir: str | None = None

        # Apply glass theme
        set_palette("dark")
        apply_theme(self)

        p = get_palette()
        self.configure(fg_color=p["bg"])

        self._build_layout()
        self._bind_shortcuts()
        self._show_step(0)

    # ── Keyboard shortcuts ────────────────────────────────────

    def _bind_shortcuts(self):
        """Bind Ctrl/Cmd keyboard shortcuts for common actions."""
        mod = "Command" if _IS_MAC else "Control"
        self.bind_all(f"<{mod}-n>", lambda e: self._new_project())
        self.bind_all(f"<{mod}-o>", lambda e: self._open_project())
        self.bind_all(f"<{mod}-s>", lambda e: self._save_project())
        self.bind_all(f"<{mod}-Shift-S>", lambda e: self._save_project_as())

    # ── Layout ───────────────────────────────────────────────

    def _build_layout(self):
        p = get_palette()

        # ── Sidebar ──
        self.sidebar = ctk.CTkFrame(self, width=220, corner_radius=0,
                                     fg_color=p["sidebar_bg"])
        self.sidebar.pack(side="left", fill="y")
        self.sidebar.pack_propagate(False)

        # App branding
        brand = ctk.CTkFrame(self.sidebar, fg_color="transparent")
        brand.pack(fill="x", padx=16, pady=(24, 4))

        ctk.CTkLabel(brand, text="Padlock",
                     font=("SF Pro Display", 20, "bold"),
                     text_color=p["text"]).pack(anchor="w")
        ctk.CTkLabel(brand, text="Probe Designer",
                     font=("SF Pro Display", 13),
                     text_color=p["text_secondary"]).pack(anchor="w")

        # Divider
        ctk.CTkFrame(self.sidebar, fg_color=p["glass_border"],
                     height=1, corner_radius=0).pack(fill="x", padx=16, pady=(16, 8))

        # ── Project actions row ──
        proj_row = ctk.CTkFrame(self.sidebar, fg_color="transparent")
        proj_row.pack(fill="x", padx=12, pady=(0, 8))

        for text, cmd in [("New", self._new_project),
                           ("Open", self._open_project),
                           ("Save", self._save_project)]:
            ctk.CTkButton(
                proj_row, text=text, command=cmd,
                font=FONTS["caption"],
                fg_color=p["surface"],
                hover_color=p["surface_hover"],
                text_color=p["text_secondary"],
                corner_radius=6, height=26, width=56,
            ).pack(side="left", padx=2)

        # Divider
        ctk.CTkFrame(self.sidebar, fg_color=p["glass_border"],
                     height=1, corner_radius=0).pack(fill="x", padx=16, pady=(0, 8))

        # Step buttons
        self._step_buttons: list[SidebarButton] = []
        for i, (key, label, icon) in enumerate(STEPS):
            btn = SidebarButton(self.sidebar, text=f"  {icon}  {label}",
                                index=i,
                                command=lambda idx=i: self._on_step_click(idx))
            btn.pack(fill="x", padx=12, pady=2)
            self._step_buttons.append(btn)

        # Spacer
        ctk.CTkFrame(self.sidebar, fg_color="transparent").pack(fill="both", expand=True)

        # Theme toggle at bottom
        self._theme_btn = ctk.CTkButton(
            self.sidebar,
            text="\u263e  Dark Mode",
            font=FONTS["caption"],
            fg_color="transparent",
            hover_color=p["sidebar_active"],
            text_color=p["sidebar_muted"],
            anchor="w",
            height=34,
            corner_radius=8,
            command=self._toggle_theme,
        )
        self._theme_btn.pack(fill="x", padx=12, pady=(0, 8))

        # Version label
        ctk.CTkLabel(self.sidebar, text="v3.0",
                     font=FONTS["caption"],
                     text_color=p["text_tertiary"]).pack(pady=(0, 12))

        # ── Content area ──
        self.content_frame = ctk.CTkFrame(self, fg_color=p["bg"],
                                           corner_radius=0)
        self.content_frame.pack(side="left", fill="both", expand=True)

        # Step frames (lazy-loaded)
        self._step_frames: dict[int, ctk.CTkFrame] = {}

        # Status bar
        self.status_bar = ctk.CTkLabel(
            self, text="Ready",
            font=FONTS["caption"],
            text_color=get_palette()["text_tertiary"],
            fg_color=get_palette()["bg_secondary"],
            anchor="w",
            height=28,
            padx=16,
        )
        self.status_bar.pack(side="bottom", fill="x")

    # ── Step navigation ──────────────────────────────────────

    def _create_step_frame(self, index: int):
        from ui_tk.step_setup import SetupStep
        from ui_tk.step_genes import GenesStep
        from ui_tk.step_variants import VariantsStep
        from ui_tk.step_params import ParamsStep
        from ui_tk.step_design import DesignStep
        from ui_tk.step_results import ResultsStep
        from ui_tk.step_export import ExportStep

        classes = [SetupStep, GenesStep, VariantsStep, ParamsStep,
                   DesignStep, ResultsStep, ExportStep]
        return classes[index](self.content_frame, self)

    def _show_step(self, index: int):
        for frame in self._step_frames.values():
            frame.pack_forget()

        if index not in self._step_frames:
            self._step_frames[index] = self._create_step_frame(index)

        self._step_frames[index].pack(fill="both", expand=True)
        self._current_step = index
        self._update_sidebar()

        frame = self._step_frames[index]
        if hasattr(frame, "on_show"):
            frame.on_show()

    def _update_sidebar(self):
        for i, btn in enumerate(self._step_buttons):
            key = STEPS[i][0]
            status = self._step_status.get(key, "pending")

            if i == self._current_step:
                btn.set_active()
            elif status == "done":
                btn.set_done()
            elif status == "error":
                btn.set_error_state()
            else:
                btn.set_default()

    def _on_step_click(self, index: int):
        self._show_step(index)

    def go_next(self):
        if self._current_step < len(STEPS) - 1:
            self.mark_step_done(STEPS[self._current_step][0])
            self._show_step(self._current_step + 1)

    def go_prev(self):
        if self._current_step > 0:
            self._show_step(self._current_step - 1)

    def mark_step_done(self, key: str):
        self._step_status[key] = "done"
        self._update_sidebar()

    def mark_step_error(self, key: str):
        self._step_status[key] = "error"
        self._update_sidebar()

    def set_status(self, msg: str):
        self.status_bar.configure(text=msg)

    def get_step_frame(self, index: int):
        if index not in self._step_frames:
            self._step_frames[index] = self._create_step_frame(index)
        return self._step_frames[index]

    # ── Theme toggle ─────────────────────────────────────────

    def _toggle_theme(self):
        if self._theme_mode == "dark":
            self._theme_mode = "light"
            set_palette("light")
            self._theme_btn.configure(text="\u2600  Light Mode")
        else:
            self._theme_mode = "dark"
            set_palette("dark")
            self._theme_btn.configure(text="\u263e  Dark Mode")

        apply_theme(self)
        p = get_palette()
        self.configure(fg_color=p["bg"])
        self.content_frame.configure(fg_color=p["bg"])
        self.sidebar.configure(fg_color=p["sidebar_bg"])
        self.status_bar.configure(fg_color=p["bg_secondary"],
                                   text_color=p["text_tertiary"])

        # Rebuild all step frames to pick up new theme
        for idx in list(self._step_frames.keys()):
            self._step_frames[idx].destroy()
            del self._step_frames[idx]
        self._show_step(self._current_step)

    # ── Project I/O ──────────────────────────────────────────

    def _update_title(self, path: str | None = None):
        """Update window title to reflect current project."""
        if path:
            self.title(f"Padlock Probe Designer \u2014 {Path(path).stem}")
        else:
            self.title("Padlock Probe Designer")

    def _new_project(self):
        self.project = ProjectData()
        self._project_path = None
        self.project_dir = None
        for key, _, _ in STEPS:
            self._step_status[key] = "pending"
        for idx in list(self._step_frames.keys()):
            self._step_frames[idx].destroy()
            del self._step_frames[idx]
        self._update_title()
        self._show_step(0)
        self.set_status("New project created.")

    def _open_project(self):
        path = filedialog.askopenfilename(
            title="Open Project",
            filetypes=[("JSON Project", "*.json"), ("All files", "*.*")]
        )
        if path:
            try:
                self.project = load_project(path)
                self._project_path = path
                self.project_dir = str(Path(path).parent)
                self._update_title(path)
                self.set_status(f"Loaded: {path}")
                # Rebuild steps to reflect loaded project
                for idx in list(self._step_frames.keys()):
                    self._step_frames[idx].destroy()
                    del self._step_frames[idx]
                self._show_step(0)
            except Exception as e:
                messagebox.showerror("Error", f"Failed to load project:\n{e}")

    def _save_project(self):
        """Save to current path if known, otherwise prompt."""
        if self._project_path:
            try:
                save_project(self.project, self._project_path)
                self.set_status(f"Saved: {self._project_path}")
            except Exception as e:
                messagebox.showerror("Error", f"Failed to save project:\n{e}")
        else:
            self._save_project_as()

    def _save_project_as(self):
        """Always prompt for save location."""
        path = filedialog.asksaveasfilename(
            title="Save Project As",
            defaultextension=".json",
            filetypes=[("JSON Project", "*.json")]
        )
        if path:
            try:
                save_project(self.project, path)
                self._project_path = path
                self.project_dir = str(Path(path).parent)
                self._update_title(path)
                self.set_status(f"Saved: {path}")
            except Exception as e:
                messagebox.showerror("Error", f"Failed to save project:\n{e}")
