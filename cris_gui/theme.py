"""Colours, the Qt style sheet and the matching Matplotlib style, for a light and a dark theme."""
from dataclasses import dataclass

import matplotlib as mpl


@dataclass(frozen=True)
class Theme:
    name: str
    bg: str
    surface: str
    surface_alt: str
    border: str
    text: str
    muted: str
    accent: str
    accent_hover: str
    accent_soft: str
    accent_text: str
    success: str
    warning: str
    warning_soft: str
    danger: str
    sidebar: str
    sidebar_text: str
    sidebar_muted: str
    sidebar_active: str
    data: str
    fit_colors: tuple
    grid: str


LIGHT = Theme(
    name="light", bg="#f3f5f9", surface="#ffffff", surface_alt="#f8fafc", border="#e2e8f0",
    text="#0f172a", muted="#64748b", accent="#4f46e5", accent_hover="#4338ca", accent_soft="#eef2ff",
    accent_text="#ffffff", success="#059669", warning="#b45309", warning_soft="#fef3c7", danger="#dc2626",
    sidebar="#0b1220", sidebar_text="#e2e8f0", sidebar_muted="#64748b", sidebar_active="#1e293b",
    data="#334155", fit_colors=("#4f46e5", "#e11d48"), grid="#e2e8f0",
)

DARK = Theme(
    name="dark", bg="#0b1220", surface="#111a2b", surface_alt="#0f1726", border="#1f2a3d",
    text="#e2e8f0", muted="#8b9ab3", accent="#6366f1", accent_hover="#818cf8", accent_soft="#1e2547",
    accent_text="#ffffff", success="#34d399", warning="#fbbf24", warning_soft="#3a2e12", danger="#f87171",
    sidebar="#070c16", sidebar_text="#e2e8f0", sidebar_muted="#5b6b85", sidebar_active="#162033",
    data="#cbd5e1", fit_colors=("#818cf8", "#fb7185"), grid="#1f2a3d",
)


def style_sheet(t: Theme) -> str:
    return f"""
* {{ font-size: 10pt; }}
QWidget {{ color: {t.text}; background: transparent; }}
QMainWindow, #Content {{ background: {t.bg}; }}
QToolTip {{ background: {t.surface}; color: {t.text}; border: 1px solid {t.border}; padding: 6px; border-radius: 6px; }}

/* sidebar */
#Sidebar {{ background: {t.sidebar}; }}
#Sidebar QLabel {{ color: {t.sidebar_text}; }}
#AppTitle {{ font-size: 13pt; font-weight: 700; color: {t.sidebar_text}; }}
#AppSubtitle {{ color: {t.sidebar_muted}; font-size: 9pt; }}
#NavButton {{
    text-align: left; padding: 10px 14px; border: none; border-radius: 8px;
    color: {t.sidebar_text}; background: transparent; font-weight: 500;
}}
#NavButton:hover {{ background: {t.sidebar_active}; }}
#NavButton:checked {{ background: {t.sidebar_active}; color: #ffffff; font-weight: 600; }}
#SidebarFooter QPushButton {{
    border: 1px solid {t.sidebar_active}; border-radius: 8px; padding: 7px 10px;
    color: {t.sidebar_text}; background: transparent;
}}
#SidebarFooter QPushButton:hover {{ background: {t.sidebar_active}; }}

/* page header */
#PageTitle {{ font-size: 17pt; font-weight: 700; }}
#PageSubtitle {{ color: {t.muted}; }}

/* cards */
#Card {{ background: {t.surface}; border: 1px solid {t.border}; border-radius: 12px; }}
#CardTitle {{ font-weight: 650; font-size: 10.5pt; }}
#CardHint, .muted {{ color: {t.muted}; }}
QLabel[muted="true"] {{ color: {t.muted}; }}
QLabel[role="metric"] {{ font-size: 16pt; font-weight: 700; }}
QLabel[role="metric-label"] {{ color: {t.muted}; font-size: 8.5pt; font-weight: 600; }}
QLabel[role="chip"] {{
    background: {t.accent_soft}; color: {t.accent}; border-radius: 9px; padding: 2px 9px; font-weight: 600;
}}
QLabel[role="warning"] {{
    background: {t.warning_soft}; color: {t.warning}; border-radius: 8px; padding: 8px 10px;
}}

/* buttons */
QPushButton, QToolButton {{
    background: {t.surface}; border: 1px solid {t.border}; border-radius: 8px;
    padding: 7px 14px; font-weight: 500;
}}
QPushButton:hover, QToolButton:hover {{ background: {t.surface_alt}; border-color: {t.muted}; }}
QPushButton:pressed, QToolButton:pressed {{ background: {t.border}; }}
QPushButton:disabled, QToolButton:disabled {{ color: {t.muted}; background: {t.surface_alt}; }}
QPushButton[kind="primary"] {{
    background: {t.accent}; color: {t.accent_text}; border: 1px solid {t.accent}; font-weight: 600;
}}
QPushButton[kind="primary"]:hover {{ background: {t.accent_hover}; border-color: {t.accent_hover}; }}
QPushButton[kind="primary"]:disabled {{ background: {t.border}; border-color: {t.border}; color: {t.muted}; }}
QPushButton[kind="ghost"] {{ background: transparent; border: 1px solid transparent; color: {t.muted}; }}
QPushButton[kind="ghost"]:hover {{ background: {t.surface_alt}; color: {t.text}; }}
QPushButton[kind="ghost"]:checked {{ background: {t.accent_soft}; border-color: {t.accent}; }}
QToolButton::menu-indicator {{ image: none; width: 0; }}

/* segmented control */
QPushButton[segment="true"] {{
    border-radius: 0; padding: 6px 14px; background: {t.surface_alt}; color: {t.muted}; margin: 0;
}}
QPushButton[segment="true"][first="true"] {{ border-top-left-radius: 8px; border-bottom-left-radius: 8px; }}
QPushButton[segment="true"][last="true"] {{ border-top-right-radius: 8px; border-bottom-right-radius: 8px; }}
QPushButton[segment="true"]:checked {{ background: {t.accent_soft}; color: {t.accent}; border-color: {t.accent}; font-weight: 600; }}

/* inputs */
QLineEdit, QDoubleSpinBox, QSpinBox, QComboBox {{
    background: {t.surface_alt}; border: 1px solid {t.border}; border-radius: 7px;
    padding: 5px 8px; selection-background-color: {t.accent}; selection-color: {t.accent_text};
}}
QLineEdit:focus, QDoubleSpinBox:focus, QSpinBox:focus, QComboBox:focus {{ border: 1px solid {t.accent}; }}
QLineEdit:disabled, QDoubleSpinBox:disabled, QSpinBox:disabled, QComboBox:disabled {{ color: {t.muted}; }}
QDoubleSpinBox::up-button, QDoubleSpinBox::down-button, QSpinBox::up-button, QSpinBox::down-button {{ width: 0; border: none; }}
QComboBox::drop-down {{ border: none; width: 22px; }}
QComboBox QAbstractItemView {{
    background: {t.surface}; border: 1px solid {t.border}; border-radius: 8px; padding: 4px;
    selection-background-color: {t.accent_soft}; selection-color: {t.text}; outline: none;
}}

QCheckBox {{ spacing: 8px; }}
QCheckBox::indicator {{ width: 16px; height: 16px; border-radius: 5px; border: 1.5px solid {t.muted}; background: {t.surface}; }}
QCheckBox::indicator:checked {{ background: {t.accent}; border-color: {t.accent}; }}
QCheckBox::indicator:hover {{ border-color: {t.accent}; }}

QSlider::groove:horizontal {{ height: 4px; background: {t.border}; border-radius: 2px; }}
QSlider::sub-page:horizontal {{ background: {t.accent}; border-radius: 2px; }}
QSlider::handle:horizontal {{
    background: {t.surface}; border: 2px solid {t.accent}; width: 12px; height: 12px; margin: -6px 0; border-radius: 8px;
}}
QSlider::handle:horizontal:disabled {{ border-color: {t.muted}; }}

/* lists and tables */
QListWidget, QTableWidget, QTextBrowser, QPlainTextEdit {{
    background: {t.surface_alt}; border: 1px solid {t.border}; border-radius: 8px; padding: 4px;
}}
QListWidget::item {{ padding: 6px 8px; border-radius: 6px; }}
QListWidget::item:selected {{ background: {t.accent_soft}; color: {t.text}; }}
QTableWidget {{ gridline-color: {t.border}; }}
QTableWidget::item:selected {{ background: {t.accent_soft}; color: {t.text}; }}
QHeaderView::section {{
    background: {t.surface}; color: {t.muted}; border: none; border-bottom: 1px solid {t.border};
    padding: 6px 8px; font-weight: 600;
}}
QTableCornerButton::section {{ background: {t.surface}; border: none; }}

QScrollArea {{ border: none; }}
QScrollBar:vertical {{ background: transparent; width: 10px; margin: 2px; }}
QScrollBar::handle:vertical {{ background: {t.border}; border-radius: 4px; min-height: 30px; }}
QScrollBar::handle:vertical:hover {{ background: {t.muted}; }}
QScrollBar:horizontal {{ background: transparent; height: 10px; margin: 2px; }}
QScrollBar::handle:horizontal {{ background: {t.border}; border-radius: 4px; min-width: 30px; }}
QScrollBar::add-line, QScrollBar::sub-line {{ width: 0; height: 0; }}
QScrollBar::add-page, QScrollBar::sub-page {{ background: none; }}

QProgressBar {{ background: {t.border}; border: none; border-radius: 2px; max-height: 3px; }}
QProgressBar::chunk {{ background: {t.accent}; border-radius: 2px; }}

QMenu {{ background: {t.surface}; border: 1px solid {t.border}; border-radius: 10px; padding: 6px; }}
QMenu::item {{ padding: 7px 18px; border-radius: 6px; }}
QMenu::item:selected {{ background: {t.accent_soft}; color: {t.text}; }}
QMenu::separator {{ height: 1px; background: {t.border}; margin: 5px 8px; }}

QStatusBar {{ background: {t.surface}; border-top: 1px solid {t.border}; color: {t.muted}; }}
QStatusBar::item {{ border: none; }}

QDialog {{ background: {t.bg}; }}
QMessageBox {{ background: {t.surface}; }}
QSplitter::handle {{ background: transparent; }}
"""


UI_FONTS = ["Inter", "Segoe UI", "SF Pro Text", "Helvetica Neue", "Helvetica", "Arial"]


def _plot_fonts():
    """Interface fonts that are installed, then Matplotlib's own (missing ones would only log warnings)."""
    from matplotlib import font_manager
    installed = {f.name for f in font_manager.fontManager.ttflist}
    return [f for f in UI_FONTS if f in installed] + ["DejaVu Sans"]


def apply_matplotlib(t: Theme):
    """Matplotlib defaults matching the theme (applies to figures drawn afterwards)."""
    mpl.rcParams.update({
        "figure.dpi": 100,
        "figure.facecolor": t.surface,
        "axes.facecolor": t.surface,
        "savefig.facecolor": t.surface,
        "axes.edgecolor": t.border,
        "axes.labelcolor": t.muted,
        "axes.titlecolor": t.text,
        "axes.titleweight": "semibold",
        "axes.titlesize": 11,
        "axes.labelsize": 9.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": True,
        "grid.color": t.grid,
        "grid.linewidth": 0.8,
        "grid.alpha": 1.0,
        "xtick.color": t.muted,
        "ytick.color": t.muted,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "text.color": t.text,
        "legend.frameon": False,
        "legend.fontsize": 8.5,
        "legend.labelcolor": t.text,
        "font.family": _plot_fonts(),
        "lines.linewidth": 1.8,
        "errorbar.capsize": 0,
    })
