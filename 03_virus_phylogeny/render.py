"""Headless coordinate rendering for the figure."""
import json
import sys
from pathlib import Path
import pymol2

def assign_ss(cmd, work):
    cmd.set("max_threads", 2)
    out = {}
    for key,p in json.loads((work/"models.json").read_text()).items():
        cmd.delete("all")
        cmd.load(p,"mol")
        cmd.dss("mol")
        out[key] = [int(a.resi) for a in cmd.get_model("mol and name CA and ss H").atom]
    (work/"ss.json").write_text(json.dumps(out))


def style(cmd):
    cmd.set("max_threads", 2)
    cmd.set("orthoscopic", 1)
    cmd.set("ray_opaque_background", 0)
    cmd.set("ray_shadows", 0)
    cmd.set("depth_cue", 0)
    cmd.set("ray_trace_fog", 0)
    cmd.set("antialias", 2)
    cmd.set("ambient", .53)
    cmd.set("specular", .15)
    cmd.set("cartoon_fancy_helices", 1)
    cmd.set("cartoon_loop_radius", .26)
    for name, rgb in {"ncore": [.075,.52,.50], "ccore": [.84,.34,.14],
                      "sirv2_mcp":[.28,.26,.55], "backbone":[.70,.74,.77]}.items():
        cmd.set_color(name, rgb)

def emit(cmd, path, size):
    cmd.png(str(path),width=size[0],height=size[1],ray=1,quiet=1)

def draw_models(cmd, work):
    import numpy as np
    rows = json.loads((work/"display.json").read_text())
    family_reference = {}
    reference_view = None
    for idx, e in enumerate(rows):
        cmd.reinitialize()
        style(cmd)
        cmd.load(e["model"],"candidate")
        cmd.load(family_reference.setdefault(e["candidate"]["family"], e["model"]), "pose_reference")
        cmd.align("candidate","pose_reference",quiet=1)
        cmd.hide("everything")
        cmd.dss("candidate")
        cmd.show("cartoon","candidate")
        cmd.color("backbone","candidate")
        for part,col in (("N","ncore"),("C","ccore")):
            v = e["fits"][part]
            if v["four_helix_match"]:
                pos = "+".join(map(str, v["render"]["near"]))
                cmd.color(col,"candidate and resi "+pos)
        cmd.orient("pose_reference")
        cmd.zoom("candidate",buffer=1)
        emit(cmd,work/f"whole{idx}.png",(520,430))
        for part,col in (("N","ncore"),("C","ccore")):
            fit = e["sirv2_fits"][part]
            detail = fit["render"]
            cmd.reinitialize()
            style(cmd)
            cmd.load(e["model"],"fragment")
            cmd.load(detail["reference"],"mcp")
            # Invert the fitted transform to place every candidate in the 3J9X frame.
            xyz = cmd.get_coords("fragment",1)
            cmd.load_coords((xyz-np.array(detail["t"]))@np.array(detail["R"]).T,"fragment",1)
            lo,hi = detail["ref_span"]
            cmd.dss("mcp")
            cmd.dss("fragment")
            cmd.hide("everything")
            region = f"mcp and resi {lo}-{hi}"
            pos = detail["near"]
            if pos:
                # Only draw close candidate residues. The intact candidate is shown alongside the locus.
                cmd.show("cartoon","fragment and resi "+"+".join(map(str,pos)))
            cmd.show("cartoon",region)
            cmd.color(col if fit["four_helix_match"] else "backbone","fragment")
            cmd.color("sirv2_mcp","mcp")
            cmd.set("cartoon_transparency",.30,"mcp")
            if reference_view is None:
                cmd.orient(region)
                cmd.zoom(region,buffer=5)
                cmd.clip("slab",400)
                reference_view = cmd.get_view()
            else:
                cmd.set_view(reference_view)
            emit(cmd, work/f"fit{idx}{part}.png",(420,340))

if __name__=="__main__":
    with pymol2.PyMOL() as session:
        job, work = sys.argv[1], Path(sys.argv[2])
        if job=="ss":
            assign_ss(session.cmd,work)
        elif job=="structure":
            draw_models(session.cmd,work)
        else:
            raise ValueError(job)
