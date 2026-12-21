# Run in the existing PyMOL session with 9fjf. No session/file is overwritten.
# Checks 8p41, superposes a copy on 9fjf, and verifies the new coordinates.
# Chain B of both is GCase. Chain A of 9fjf is LIMP-2; A of 8p41 is GCase.
python
from pymol import cmd
import numpy as np


def _gc32_ca(model, chain="B"):
    # One C-alpha per author residue number + residue name, blank alt before A.
    records = {}
    for a in model.atom:
        if a.chain != chain or a.name != "CA" or a.symbol != "C":
            continue
        if a.alt.strip() not in ("", "A"):
            continue
        key = (a.resi, a.resn)
        if key not in records or not a.alt.strip():
            records[key] = a.coord
    return records


def _gc32_fit(model, target):
    ca = _gc32_ca(model)
    keys = sorted(ca.keys() & target.keys())
    ligand = [a for a in model.atom if a.resn == "WYC" and
              a.chain == "A" and a.resi == "509" and a.symbol not in ("H", "D")]
    print("8P41: B CA = %d, matched = %d, WYC A509 heavy atoms = %d" %
          (len(ca), len(keys), len(ligand)))
    if len(keys) < 400 or len(_gc32_ca(model, "A")) < 400 or not ligand:
        raise ValueError("matched=%d, WYC A509=%d, neighbor CA=%d" %
                         (len(keys), len(ligand), len(_gc32_ca(model, "A"))))
    x = np.asarray([ca[k] for k in keys], dtype=float)
    y = np.asarray([target[k] for k in keys], dtype=float)
    xc, yc = x.mean(0), y.mean(0)
    # Kabsch rotation, no outlier rejection. All atoms move as one rigid body.
    u, s, vt = np.linalg.svd((x-xc).T @ (y-yc))
    if s[-1] < 1.e-8:
        raise ValueError("degenerate coordinates")
    if np.linalg.det(u @ vt) < 0:
        u[:, -1] *= -1
    rot = u @ vt
    aligned = (x-xc) @ rot + yc
    rms = float(np.sqrt(np.mean(np.sum((aligned-y)**2, axis=1))))
    if not np.isfinite(rms) or rms < 0.0005:
        raise ValueError("zero or invalid RMSD - check source objects")
    xyz = np.asarray([a.coord for a in model.atom], dtype=float)
    if not np.isfinite(xyz).all():
        raise ValueError("nonfinite atom coordinates")
    for a, p in zip(model.atom, ((xyz-xc) @ rot + yc).tolist()):
        a.coord = p
    return keys, y, rms


def _gc32_run():
    objs = {n.lower(): n for n in cmd.get_names("objects")}
    if "9fjf" not in objs:
        raise ValueError("Open the session with 9fjf first")
    ref = objs["9fjf"]
    reference = cmd.get_model(ref, 1)
    target = _gc32_ca(reference)
    print("9FJF: B CA = %d" % len(target))
    if len(target) < 400 or len(_gc32_ca(reference, "A")) < 250:
        raise ValueError("Check 9fjf, B CA=%d, A CA=%d" %
                         (len(target), len(_gc32_ca(reference, "A"))))
    attempts = []
    for source in ("session", "cif", "pdb"):
        temporary = None
        try:
            if source == "session":
                if "8p41" not in objs:
                    raise ValueError("8p41 missing")
                mobile = cmd.get_model(objs["8p41"], 1)
            else:
                # Only the public 8P41 entry is requested, never the user's session.
                temporary = cmd.get_unused_name("tmpGC32")
                cmd.fetch("8p41", temporary, type=source, async_=0, zoom=0)
                mobile = cmd.get_model(temporary, 1)
            keys, y, rms = _gc32_fit(mobile, target)
            break
        except Exception as e:
            attempts.append(source + " " + str(e))
            print("GCase check:", attempts[-1])
        finally:
            if temporary and temporary in cmd.get_names("objects"):
                cmd.delete(temporary)
    else:
        raise ValueError(attempts[0] + " | reload failed, see console")

    # load_model creates a separate object. Check RMSD again from its stored atoms.
    fitobj = cmd.get_unused_name("gcase32fit")
    cmd.load_model(mobile, fitobj, state=1, zoom=0)
    saved = _gc32_ca(cmd.get_model(fitobj, 1))
    new_xyz = np.asarray([saved[k] for k in keys], dtype=float)
    check = float(np.sqrt(np.mean(np.sum((new_xyz-y)**2, axis=1))))
    if not np.isfinite(check) or abs(check-rms) > 0.001:
        cmd.disable(fitobj)
        raise ValueError("copy verification failed")
    lig = cmd.get_unused_name("lig32")
    nbr = cmd.get_unused_name("neighbor32")
    cmd.select(lig, fitobj + " and resn WYC and chain A and resi 509")
    cmd.select(nbr, fitobj + " and polymer.protein and chain A")
    if not cmd.count_atoms(lig) or not cmd.count_atoms(nbr):
        cmd.disable(fitobj)
        raise ValueError("Check WYC A509 and GCase A in the copy")
    cmd.deselect()
    cmd.hide("everything", fitobj)
    cmd.show("cartoon", nbr)
    cmd.color("teal", nbr)
    cmd.set("cartoon_transparency", 0.4, fitobj)
    cmd.show("sticks", lig)
    cmd.color("magenta", lig)
    cmd.set("stick_radius", 0.35, fitobj)
    cmd.enable(ref)
    cmd.enable(fitobj)
    for name in ("8p41", "8p3e", "d31"):
        if name in objs:
            cmd.disable(objs[name])
    cmd.zoom("(%s and polymer.protein and chain A+B) or %s or %s" %
             (ref, nbr, lig), buffer=5, complete=1)
    print("New object:", fitobj, "Selections:", lig, nbr)
    msg = "8P41 (%s) | %d CA pairs | RMSD %.3f A | %s" % (source, len(keys), check, fitobj)
    print(msg)
    cmd.wizard("message", msg)


try:
    _gc32_run()
except Exception as _gc32_error:
    print("GCase check stopped:", _gc32_error)
    cmd.wizard("message", "STOP | " + str(_gc32_error).replace("\n", " ")[:100])
python end
