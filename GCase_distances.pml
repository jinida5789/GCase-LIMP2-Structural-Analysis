# For the open PyMOL session after GCase_32_check.pml. Run once by drag and drop.
# No fitting, fetching, coordinate changes, file writes or deletion.
# Uses 9FJF chain A protein as LIMP-2, excluding water and sugars.
# Assess 8P3E WSI B501, aligned 8P41 WYC A509 and that copy's chain A protein.
# One dashed line per scene. Check31 / Check32 / CheckNeighbor.
python
import math
import numpy as np
from pymol import cmd


def _gcd_atoms(query):
    atoms = [a for a in cmd.get_model(query, 1).atom
             if a.symbol.upper() not in ("H", "D") and a.alt.strip() in ("", "A")]
    if not atoms:
        raise ValueError("Empty atom selection: " + query)
    return atoms


def _gcd_rms(obj, ref):
    def ca(name):
        records = {}
        for a in _gcd_atoms(name + " and chain B and polymer.protein and name CA"):
            key = a.resi, a.resn
            if not a.alt.strip() or key not in records:
                records[key] = a.coord
        return records
    x, y = ca(obj), ca(ref)
    shared = sorted(x.keys() & y.keys())
    if len(shared) < 400:
        raise ValueError("Check %s: only %d matched CA" % (obj, len(shared)))
    diff = np.asarray([x[k] for k in shared], float) - np.asarray([y[k] for k in shared], float)
    current = float(np.sqrt(np.mean(np.sum(diff * diff, axis=1))))
    print("Current %s vs %s: %d CA pairs, %.4f A RMSD" % (obj, ref, len(shared), current))
    if not math.isfinite(current) or current < 0.0005 or current > 5.0:
        raise ValueError("Check alignment of %s: RMSD %.3f A" % (obj, current))
    return len(shared), current


def _gcd_minimum(left, right):
    # Compare every pair, in small blocks to avoid a large temporary array.
    x = np.asarray([a.coord for a in left], dtype=float)
    y = np.asarray([b.coord for b in right], dtype=float)
    if not len(x) or not len(y) or not (np.isfinite(x).all() and np.isfinite(y).all()):
        raise ValueError("Missing or invalid coordinates")
    best = (float("inf"), -1, -1)
    for start in range(0, len(x), 32):
        delta = x[start:start+32, None, :] - y[None, :, :]
        d2 = np.einsum("ijk,ijk->ij", delta, delta)
        i, j = np.unravel_index(d2.argmin(), d2.shape)
        best = min(best, (float(d2[i, j]), start + int(i), int(j)))
    return math.sqrt(best[0]), left[best[1]], right[best[2]]


def _gcd_measure(obj, query, ref, target):
    mobile = _gcd_atoms(query)
    minimum, a, b = _gcd_minimum(mobile, target)
    left = "(%s and index %d)" % (obj, a.index)
    right = "(%s and index %d)" % (ref, b.index)
    if cmd.count_atoms(left) != 1 or cmd.count_atoms(right) != 1:
        raise ValueError("Check atom indices in " + obj)
    verify = float(cmd.get_distance(left, right, state=1))
    if not math.isfinite(verify) or abs(verify - minimum) > 0.001:
        raise ValueError("Mismatch between coordinate and PyMOL distances in " + obj)
    print("%s to LIMP-2: %d x %d atoms, minimum %.5f A" %
          (query, len(mobile), len(target), minimum))
    return minimum, left, right


def _gcd_draw(title, result):
    distance, a, b = result
    name = cmd.get_unused_name(title)
    cmd.distance(name, a, b, cutoff=distance + 1.0, mode=0, label=1)
    for option, value in (("dash_color", "black"), ("dash_width", 3),
                          ("dash_radius", 0.10), ("dash_length", 0.6),
                          ("dash_gap", 0.4), ("label_font_id", 7),
                          ("label_color", "black"), ("label_size", 28),
                          ("label_position", [0, 2, 20]),
                          ("label_bg_color", "white"), ("label_bg_transparency", 0)):
        cmd.set(option, value, name)
    return name


def _gcd_view(selections):
    # Match both panels to the projected union of the visible atoms.
    # Keep the current camera rotation and leave a margin around the surface.
    original = list(cmd.get_view())
    try:
        points = np.vstack([cmd.get_coords(sel, 1) for sel in selections])
        r = np.asarray(original[:9], dtype=float).reshape((3, 3))
        projected = points @ r
        lo, hi = projected.min(axis=0), projected.max(axis=0)
        origin = ((lo+hi) / 2.0) @ r.T
        width, height = cmd.get_viewport()
        aspect = min(float(width)/float(height), 1.40)
        x, y, z = (hi-lo) / 2.0 + 6.5
        fov = math.radians(cmd.get_setting_float("field_of_view"))
        distance = max(max(x/aspect, y) / math.tan(fov/2.0), z+2)
        view = original[:]
        view[9:12] = [0.0, 0.0, -float(distance)]
        view[12:15] = origin.tolist()
        view[15:17] = [float(distance-z), float(distance+z)]
        view[17] = abs(view[17]) if abs(view[17]) > 1 else math.degrees(fov)
        cmd.set_view(tuple(view), animate=0)
    except Exception as exc:
        print("Using PyMOL zoom for framing:", exc)
        cmd.zoom(" or ".join("("+s+")" for s in selections), buffer=4, complete=1)
    return cmd.get_view()


def _gcd_run():
    names = list(cmd.get_names("objects"))
    objs = {n.lower(): n for n in names}
    if "9fjf" not in objs or "8p3e" not in objs:
        raise ValueError("Open the session containing both 9fjf and aligned 8p3e")
    ref, m31 = objs["9fjf"], objs["8p3e"]
    copies = [n for n in names if n.lower().startswith("gcase32fit")]
    active = [n for n in copies if n in cmd.get_names("objects", enabled_only=1)]
    if len(active) == 1:
        m32 = active[0]
    elif len(copies) == 1:
        m32 = copies[0]
    else:
        raise ValueError("Enable one checked gcase32fit copy. Original 8p41 is not used.")
    limp = ref + " and chain A and polymer.protein"
    base = ref + " and chain B and polymer.protein"
    wsi = m31 + " and resn WSI and chain B and resi 501"
    wyc = m32 + " and resn WYC and chain A and resi 509"
    adj = m32 + " and chain A and polymer.protein"
    print("Using aligned copy:", m32)
    _gcd_rms(m31, ref)
    _gcd_rms(m32, ref)
    target = _gcd_atoms(limp)
    values = [_gcd_measure(obj, query, ref, target)
              for obj, query in ((m31, wsi), (m32, wyc), (m32, adj))]
    msg = "To LIMP-2 (A)  |  31: %.3f  |  32: %.3f  |  Neighbor: %.3f" % tuple(v[0] for v in values)
    print(msg)
    try:
        cmd.set("label_distance_digits", 1)
        cmd.set("float_labels", 1)
        cmd.set("orthoscopic", 1)
        cmd.enable(ref)
        cmd.enable(m31)
        cmd.enable(m32)
        for n in names:
            if n.lower() in ("8p41", "d31", "d32") or n.lower().startswith("gcgap"):
                cmd.disable(n)
        cmd.deselect()
        cmd.show("sticks", wsi)
        cmd.show("sticks", wyc)
        cmd.show("cartoon", adj)
        cmd.set("cartoon_transparency", 0.52, m32)
        cmd.set("stick_radius", 0.38, m32)
        cmd.set("stick_radius", 0.38, m31)
        labels = [_gcd_draw(t, v) for t, v in zip(("gcGap31", "gcGap32", "gcGapAdj"), values)]
        common = _gcd_view([base, limp, wsi, wyc, adj])
        for key, pos in (("Check31", 0), ("CheckNeighbor", 2), ("Check32", 1)):
            cmd.disable(m32 if pos == 0 else m31)
            cmd.enable(m31 if pos == 0 else m32)
            for idx, lab in enumerate(labels):
                (cmd.enable if idx == pos else cmd.disable)(lab)
            cmd.set_view(common, animate=0)
            cmd.scene(key, "store")
    except Exception as exc:
        print("Measurements OK, drawing stopped:", exc)
        msg += " | Check display"
    cmd.wizard("message", msg)


try:
    _gcd_run()
except Exception as _gcd_exc:
    print("Distance check stopped:", _gcd_exc)
    cmd.wizard("message", "STOP | " + str(_gcd_exc).replace("\n", " ")[:105])
python end
