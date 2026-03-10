"""Apple Glass UI custom widgets built on customtkinter."""
from __future__ import annotations
import tkinter as tk
import customtkinter as ctk
from ui_tk.theme import get_palette, FONTS


class GlassCard(ctk.CTkFrame):
    """A frosted-glass card panel with rounded corners and subtle border."""

    def __init__(self, parent, title: str = "", **kw):
        p = get_palette()
        kw.setdefault("fg_color", p["glass"])
        kw.setdefault("border_color", p["glass_border"])
        kw.setdefault("border_width", 1)
        kw.setdefault("corner_radius", 14)
        super().__init__(parent, **kw)

        if title:
            ctk.CTkLabel(self, text=title, font=FONTS["subheading"],
                         text_color=p["text"]).pack(
                anchor="w", padx=16, pady=(12, 4))


class StatusBadge(ctk.CTkLabel):
    """Small pill badge showing pass/fail/pending status."""

    def __init__(self, parent, **kw):
        p = get_palette()
        kw.setdefault("corner_radius", 8)
        kw.setdefault("font", FONTS["caption"])
        super().__init__(parent, **kw)
        self.set_pending()

    def set_ok(self, text: str = "Pass"):
        p = get_palette()
        self.configure(text=f"  {text}  ",
                       fg_color=p["badge_green"],
                       text_color=p["green"])

    def set_error(self, text: str = "Fail"):
        p = get_palette()
        self.configure(text=f"  {text}  ",
                       fg_color=p["badge_red"],
                       text_color=p["red"])

    def set_warn(self, text: str = "Warning"):
        p = get_palette()
        self.configure(text=f"  {text}  ",
                       fg_color=p["badge_yellow"],
                       text_color=p["yellow"])

    def set_pending(self, text: str = "Pending"):
        p = get_palette()
        self.configure(text=f"  {text}  ",
                       fg_color=p["badge_muted"],
                       text_color=p["text_tertiary"])


class LogPanel(ctk.CTkFrame):
    """Console-style log with monospace text and auto-scroll."""

    def __init__(self, parent, height: int = 160, **kw):
        p = get_palette()
        kw.setdefault("fg_color", p["glass"])
        kw.setdefault("corner_radius", 12)
        kw.setdefault("border_color", p["glass_border"])
        kw.setdefault("border_width", 1)
        super().__init__(parent, **kw)

        self.text = tk.Text(self, height=height // 20,
                            wrap="word",
                            bg=p["glass"],
                            fg=p["text_secondary"],
                            insertbackground=p["text"],
                            font=FONTS["mono_small"],
                            state="disabled",
                            borderwidth=0, highlightthickness=0,
                            padx=12, pady=8,
                            relief="flat")
        self.text.pack(fill="both", expand=True, padx=2, pady=2)

    def log(self, message: str):
        try:
            if not self.winfo_exists():
                return
            self.text.configure(state="normal")
            self.text.insert("end", message + "\n")
            self.text.see("end")
            self.text.configure(state="disabled")
        except tk.TclError:
            pass  # widget destroyed mid-callback

    def clear(self):
        try:
            if not self.winfo_exists():
                return
            self.text.configure(state="normal")
            self.text.delete("1.0", "end")
            self.text.configure(state="disabled")
        except tk.TclError:
            pass  # widget destroyed mid-callback


class SidebarButton(ctk.CTkButton):
    """Apple-style sidebar navigation button with active/done states."""

    def __init__(self, parent, text: str, index: int, command=None, **kw):
        p = get_palette()
        super().__init__(
            parent,
            text=text,
            command=command,
            font=FONTS["body"],
            text_color=p["sidebar_text"],
            fg_color="transparent",
            hover_color=p["sidebar_active"],
            anchor="w",
            height=38,
            corner_radius=10,
            **kw
        )
        self._index = index
        self._state_name = "pending"

    def set_active(self):
        p = get_palette()
        self.configure(fg_color=p["sidebar_active"],
                       text_color=p["accent"],
                       font=(*FONTS["body"][:2], "bold"))
        self._state_name = "active"

    def set_done(self):
        p = get_palette()
        self.configure(fg_color="transparent",
                       text_color=p["green"],
                       font=FONTS["body"])
        self._state_name = "done"

    def set_default(self):
        p = get_palette()
        self.configure(fg_color="transparent",
                       text_color=p["sidebar_text"],
                       font=FONTS["body"])
        self._state_name = "pending"

    def set_error_state(self):
        p = get_palette()
        self.configure(fg_color="transparent",
                       text_color=p["red"],
                       font=FONTS["body"])
        self._state_name = "error"


class GlassEntry(ctk.CTkEntry):
    """Styled text entry with glass appearance."""

    def __init__(self, parent, **kw):
        p = get_palette()
        kw.setdefault("fg_color", p["input_bg"])
        kw.setdefault("border_color", p["input_border"])
        kw.setdefault("text_color", p["text"])
        kw.setdefault("corner_radius", 10)
        kw.setdefault("height", 36)
        super().__init__(parent, **kw)


class GlassButton(ctk.CTkButton):
    """Primary action button with Apple glass styling."""

    def __init__(self, parent, text: str, accent: bool = True, **kw):
        p = get_palette()
        if accent:
            kw.setdefault("fg_color", p["accent"])
            kw.setdefault("hover_color", p["accent_hover"])
            kw.setdefault("text_color", "#ffffff")
        else:
            kw.setdefault("fg_color", p["surface"])
            kw.setdefault("hover_color", p["surface_hover"])
            kw.setdefault("text_color", p["text"])
        kw.setdefault("corner_radius", 10)
        kw.setdefault("height", 38)
        kw.setdefault("font", FONTS["body"])
        super().__init__(parent, text=text, **kw)


class GlassSegmentedButton(ctk.CTkSegmentedButton):
    """Apple-style segmented control."""

    def __init__(self, parent, values: list[str], **kw):
        p = get_palette()
        kw.setdefault("fg_color", p["glass"])
        kw.setdefault("selected_color", p["accent"])
        kw.setdefault("unselected_color", p["surface"])
        kw.setdefault("corner_radius", 10)
        kw.setdefault("font", FONTS["body"])
        super().__init__(parent, values=values, **kw)
