#!/usr/bin/env python3
"""
render_fig6.py -- Figure 6: the best attack-competent docked model.

RUN FROM THE PROJECT ROOT:

    cd /Users/evamoon/Desktop/asyn_project
    /Applications/PyMOL.app/Contents/bin/pymol -cq 05_docking/render_fig6.py

WHAT IS RENDERED
    Run 1 (CTSB_wt + pep_G14), model complex_54w.pdb: the lowest d_cat across
    all pre-registered runs at 3.39 A. Cys29 SG and the Gly14 carbonyl carbon
    are shown as spheres with the distance drawn between them.

WHAT THE LEGEND MUST SAY
    This is the single best model, drawn from the ONE starting conformer that
    reached attack geometry, in a run whose hypothesis was NOT SUPPORTED. It
    illustrates what an attack-competent geometry looks like. It is NOT evidence
    that cathepsin B engages this site, and the legend must say so.

CHANGES FROM render_panel_c.py
    - distance label now shows 2 decimals (3.39, not 3.4)
    - opaque_background forced, so the PNG has no alpha channel
    - zoom buffer 6 -> 3, which removes the empty white band
    - output 3000 x 2400 at 600 dpi = 5.00 x 4.00 in, matching the Prism graphs
    - output renamed Figure6_base.png

OUTPUT
    figures/Figure6_base.png          <- this is the one you label and submit
    figures/Figure6_closeup.png       <- for your own checking only
    figures/Figure6.pse               <- editable session
"""

import os

from pymol import cmd

MODEL = "05_docking/runs/run1/water/complex_54w.pdb"
OUT = "figures"
CYS, P1 = 29, 14          # Cys29 SG  ->  Gly14 carbonyl carbon
D_EXPECT = 3.39


def main():
    os.makedirs(OUT, exist_ok=True)
    if not os.path.isfile(MODEL):
        raise SystemExit(f"ERROR: {MODEL} not found. Run from the project root.")

    cmd.reinitialize()
    cmd.load(MODEL, "cx")
    cmd.hide("everything")

    # enzyme = chain A (HADDOCK merges light and heavy under one segid);
    # peptide = chain B.
    cmd.show("cartoon", "chain A")
    cmd.color("grey80", "chain A")
    cmd.set("cartoon_transparency", 0.55, "chain A")

    cmd.show("sticks", "chain B and not hydro")
    cmd.color("marine", "chain B and elem C")

    # catalytic machinery and the occluding loop
    for sel, name, colour in (
            (f"chain A and resi {CYS}", "cat_cys", "yellow"),
            ("chain A and resi 199", "cat_his", "salmon"),
            ("chain A and resi 110+111", "occl", "palegreen"),
            ("chain A and resi 22+23", "latch", "wheat")):
        cmd.select(name, f"{sel} and not hydro")
        cmd.show("sticks", name)
        cmd.color(colour, f"{name} and elem C")

    sg = f"chain A and resi {CYS} and name SG"
    p1c = f"chain B and resi {P1} and name C"
    if cmd.count_atoms(sg) != 1 or cmd.count_atoms(p1c) != 1:
        raise SystemExit("ERROR: could not select SG and/or the P1 carbonyl C")

    cmd.show("spheres", f"({sg}) or ({p1c})")
    cmd.set("sphere_scale", 0.28)
    cmd.color("orange", sg)
    cmd.color("red", p1c)

    d = cmd.get_distance(sg, p1c)
    cmd.distance("d_cat", sg, p1c)
    cmd.color("black", "d_cat")
    cmd.set("dash_width", 3.0)
    cmd.set("dash_gap", 0.28)
    cmd.set("label_size", 20)
    cmd.set("label_color", "black")
    cmd.set("label_distance_digits", 2)      # 3.39, not 3.4
    cmd.hide("labels", "d_cat")   # number is added in PowerPoint instead
    print(f"  measured d_cat in the render = {d:.2f} A  (CSV says {D_EXPECT})")
    if abs(d - D_EXPECT) > 0.02:
        raise SystemExit("ERROR: rendered distance disagrees with the CSV. "
                         "Wrong model or wrong atoms - do not publish this.")

    cmd.bg_color("white")
    cmd.set("ray_opaque_background", 1)
    cmd.set("opaque_background", 1)          # no alpha channel in the PNG
    cmd.set("antialias", 2)
    cmd.set("ray_shadows", 0)
    cmd.set("specular", 0.15)

    cmd.orient("chain B or cat_cys")
    cmd.zoom("chain B or cat_cys", 3)        # was 6; 3 removes the white band
    cmd.ray(3000, 2400)                      # 5.00 x 4.00 in at 600 dpi
    cmd.png(f"{OUT}/Figure6_base.png", dpi=600)
    print(f"  wrote {OUT}/Figure6_base.png")

    cmd.zoom(f"({sg}) or ({p1c})", 5)
    cmd.ray(3000, 2400)
    cmd.png(f"{OUT}/Figure6_closeup.png", dpi=600)
    print(f"  wrote {OUT}/Figure6_closeup.png")

    cmd.save(f"{OUT}/Figure6.pse")
    print(f"  wrote {OUT}/Figure6.pse  (editable session)")
    print("\n  LEGEND MUST STATE: single best model, from the one conformer that")
    print("  reached attack geometry, in a run whose hypothesis was NOT")
    print("  supported. An illustration of the geometry, not evidence of it.")


main()
