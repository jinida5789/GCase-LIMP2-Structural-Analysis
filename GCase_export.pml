# Drag this file into the open GCase_31_32 session AFTER running GCase_distances.
# Uses the three stored views. No downloads, new fits or coordinate changes.
# Output: one new folder in Downloads, without overwriting any previous export.
python
from pymol import cmd
from pathlib import Path
from datetime import datetime
import os
import struct


def _gc_panel_figure(folder, first, second):
    # Compose an original two-panel plate. Keep both PyMOL renders at native
    # size and add headings/key outside them. The separate PNGs are untouched.
    from pymol.Qt import QtGui as G
    panels = [G.QImage(str(first)), G.QImage(str(second))]
    if any(im.isNull() for im in panels):
        raise RuntimeError("Could not read the rendered panels")
    w, h = panels[0].width(), panels[0].height()
    if panels[1].size() != panels[0].size():
        raise RuntimeError("The two panels have different dimensions")
    top, foot = 174, 160
    rgb = getattr(G.QImage, "Format_RGB32", None)
    if rgb is None:
        rgb = G.QImage.Format.Format_RGB32
    page = G.QImage(2*w, h+top+foot, rgb)
    page.fill(G.QColor("white"))
    painter = G.QPainter(page)
    ink, muted, hair = "#172632", "#3c5263", "#c9d2d9"

    def font(sz, bold=False):
        f = G.QFont("Arial")
        f.setPixelSize(sz)
        f.setBold(bold)
        return f

    def measure(s, sz, bold=False):
        return G.QFontMetrics(font(sz, bold)).horizontalAdvance(s)

    def textat(x, baseline, s, sz, color=ink, bold=False):
        painter.setFont(font(sz, bold))
        painter.setPen(G.QColor(color))
        painter.drawText(int(x), int(baseline), s)

    def line(x1, y1, x2, y2, color, width):
        pen = G.QPen(G.QColor(color))
        pen.setWidth(width)
        painter.setPen(pen)
        painter.drawLine(int(x1), int(y1), int(x2), int(y2))

    def paint_color(color, fallback, whiten=0.0):
        try:
            vals = cmd.get_color_tuple(cmd.get_color_index(color))
            return G.QColor(*(int(round(255*(v*(1-whiten)+whiten))) for v in vals))
        except Exception:
            return G.QColor(fallback)

    def dot(x, y, color, radius=27):
        painter.setPen(color)
        painter.setBrush(color)
        painter.drawEllipse(int(x-radius), int(y-radius), 2*radius, 2*radius)

    try:
        try:
            painter.setRenderHint(G.QPainter.Antialiasing, True)
        except AttributeError:
            painter.setRenderHint(G.QPainter.RenderHint.Antialiasing, True)
        headings = (("a", "Compound 31 (WSI)", "PDB 8P3E", "orange", "#ff8000"),
                    ("b", "Compound 32 (WYC)", "PDB 8P41", "magenta", "#ff00ff"))
        for i, (letter, title, code, color, fallback) in enumerate(headings):
            offset = i*w
            painter.drawImage(offset, top, panels[i])
            textat(offset+48, 114, letter, 108, bold=True)
            dot(offset+198, 87, paint_color(color, fallback), 29)
            cap = 85
            while measure(title, cap, True) + measure(code, 67) > w-385:
                cap -= 1
            textat(offset+266, 116, title, cap, bold=True)
            textat(offset+w-54-measure(code, 67), 114, code, 67, muted)
            line(offset+48, top-9, offset+w-48, top-9, hair, 3)
        line(w, top+25, w, top+h-25, "#d7dfe3", 3)
        items = (("GCase", paint_color("gray70", "#aaaaaa")),
                 ("LIMP-2", paint_color("lightblue", "#bfbfef")),
                 ("Adjacent GCase", paint_color("teal", "#78bdb8", 0.47)),
                 ("Minimum distance (\u00c5)", None))
        size, spacing = 77, 172
        def item_width(s, c):
            return (247 if c is None else 103) + measure(s, size)
        while sum(item_width(*a) for a in items)+3*spacing > 2*w-140:
            size -= 1
        start = (2*w - sum(item_width(*a) for a in items) - 3*spacing)//2
        y0 = top+h
        line(48, y0+3, 2*w-48, y0+3, hair, 3)
        for label, c in items:
            if c is None:
                for j in range(5):
                    line(start+42*j, y0+79, start+42*j+19, y0+79, "#111111", 8)
                shift = 247
            else:
                painter.fillRect(start, y0+49, 64, 64, c)
                shift = 103
            textat(start+shift, y0+107, label, size)
            start += item_width(label, c) + spacing
    finally:
        painter.end()
    page.setDotsPerMeterX(round(600/0.0254))
    page.setDotsPerMeterY(round(600/0.0254))
    out = folder/"Figure1.png"
    if not page.save(str(out), "PNG"):
        raise RuntimeError("Could not save Figure1.png")
    return out


def _gc_render_export():
    plans = (("Check31", "gcgap31", "Figure1A_31.png"),
             ("Check32", "gcgap32", "Figure1B_32.png"),
             ("CheckNeighbor", "gcgapadj", "Neighbor_check.png"))
    if hasattr(cmd, "get_scene_list"):
        scenes = set(cmd.get_scene_list())
        absent = [s for s, _, _ in plans if s not in scenes]
        if absent:
            raise RuntimeError("Missing scene " + absent[0] + ". Run GCase_distances first.")
    parent = Path.home()/"Downloads"
    if not parent.is_dir():
        parent = Path.home()
    folder = parent/("GCase_Figure1_" + datetime.now().strftime("%Y%m%d_%H%M%S_%f"))
    folder.mkdir()
    print("GCase export folder:", str(folder))
    outputs, previous = [], {}
    common = None
    try:
        for setting, val in (("ray_opaque_background", 1), ("ray_shadows", 0),
                             ("ray_trace_mode", 0), ("antialias", 1)):
            try:
                previous[setting] = cmd.get(setting)
                cmd.set(setting, val)
            except Exception as ex:
                print("Optional setting:", setting, ex)
        for scene, prefix, fname in plans:
            cmd.scene(scene, "recall", animate=0)
            if common is None:
                common = cmd.get_view()
            cmd.set_view(common, animate=0)
            on = [n.lower() for n in cmd.get_names("objects", enabled_only=1)]
            labels = [n for n in on if n.startswith("gcgap")]
            if len(labels) != 1 or not labels[0].startswith(prefix):
                raise RuntimeError("Check the distance objects in " + scene)
            if "9fjf" not in on or "8p41" in on:
                raise RuntimeError("Check the reference and fitted objects in " + scene)
            has_32 = any(n.startswith("gcase32fit") for n in on)
            if ("8p3e" in on) != (scene == "Check31") or has_32 != (scene != "Check31"):
                raise RuntimeError("Check the active ligand in " + scene)
            destination = folder/fname
            print("Rendering", fname)
            cmd.png(str(destination), width=2100, height=1500, dpi=600, ray=1, quiet=0)
            with destination.open("rb") as stream:
                header = stream.read(24)
            if header[:8] != b"\x89PNG\r\n\x1a\n" or struct.unpack(">II", header[16:24]) != (2100, 1500):
                raise RuntimeError("Check export resolution for " + fname)
            outputs.append(destination)
    finally:
        for key, old in previous.items():
            try:
                cmd.set(key, old)
            except Exception:
                pass
        cmd.scene("Check32", "recall", animate=0)
    try:
        plate = _gc_panel_figure(folder, outputs[0], outputs[1])
        print("Report figure:", plate)
        status = "DONE | Figure1.png + 3 single panels"
    except Exception as exc:
        print("The three original renders are saved. Layout error:", str(exc))
        status = "3 PNGs only | " + str(exc)[:55]
    cmd.wizard("message", status+" | "+str(folder))
    if os.name == "nt":
        try:
            os.startfile(str(folder))
        except OSError:
            pass


try:
    _gc_render_export()
except Exception as _gc_export_error:
    print("GCase export:", _gc_export_error)
    cmd.wizard("message", "STOP | "+str(_gc_export_error).replace("\n", " ")[:116])
python end
