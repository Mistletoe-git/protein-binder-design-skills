"""Reproduce the README figure and two editable PyMOL scenes from deposited 1RSU."""
import argparse
import hashlib
import json
from pathlib import Path


def label_font(size, bold=False):
    from PIL import ImageFont
    names = ("arialbd.ttf", "DejaVuSans-Bold.ttf") if bold else ("arial.ttf", "DejaVuSans.ttf")
    for name in names:
        try:
            return ImageFont.truetype(name, size)
        except OSError:
            continue
    return ImageFont.load_default(size=size)


def assemble(out):
    from PIL import Image, ImageChops, ImageDraw, ImageOps

    canvas = Image.new("RGB", (1260, 504), "white")
    draw = ImageDraw.Draw(canvas)
    left = Image.open(out / "overview.png").convert("RGB")
    # Find the model bounds using the rendered corner as background.
    bounds = ImageChops.difference(left, Image.new("RGB", left.size, left.getpixel((0, 0)))).getbbox()
    if bounds is None:
        raise ValueError("The overview render is blank.")
    left = ImageOps.contain(ImageOps.expand(left.crop(bounds), border=12, fill="white"), (465, 381))
    right = ImageOps.fit(Image.open(out / "pocket.png").convert("RGB"), (705, 390))
    canvas.paste(left, (26 + (465-left.width)//2, 67 + (390-left.height)//2))
    canvas.paste(right, (529, 56))
    title, legend = label_font(21, True), label_font(17)
    draw.text((35, 17), "Streptavidin with bound peptide", font=title, fill="#192f35")
    draw.text((530, 17), "Strep-tag II in the biotin-binding pocket", font=title, fill="#192f35")
    draw.line((509, 10, 509, 447), fill="#d8e1e1", width=2)
    draw.line((35, 454, 1233, 454), fill="#d8e1e1")
    for x, color, text in [(40, "#479a9e", "Core streptavidin"), (253, "#245a66", "Pocket surface"),
                            (460, "#ff8818", "Peptide carbons")]:
        draw.rounded_rectangle((x, 473, x + 14, 487), 3, fill=color)
        draw.text((x + 22, 468), text, font=legend, fill="#253b3d")
    draw.text((1001, 468), "PDB 1RSU   |   X-ray, 1.70 Å", font=legend, fill="#253b3d")
    canvas.save(out / "1rsu-pocket.png", optimize=True)


def render(out):
    import numpy as np
    from pymol2 import PyMOL

    source = Path(__file__).resolve().parents[1] / "skills/protein-binder-design/examples/1rsu.pdb"
    digest = hashlib.sha256(source.read_bytes()).hexdigest()
    if digest != "929e5249829134d8ef8488b1a8cb2efa0b8a5210ef19b4e558ce61557d7a0e5e":
        raise ValueError("The deposited 1RSU coordinate file differs from the figure reference.")
    out.mkdir(parents=True, exist_ok=False)
    with PyMOL() as session:
        cmd = session.cmd
        cmd.load(str(source), "reference")
        cmd.remove("solvent")
        cmd.remove("chain B and resi 55 and alt A")
        cmd.create("streptavidin", "reference and chain B")
        cmd.create("peptide", "reference and chain P")
        cmd.delete("reference")
        if not cmd.count_atoms("streptavidin") or cmd.count_atoms("peptide and name CA") != 8:
            raise ValueError("Expected streptavidin and eight coordinate-resolved peptide residues.")
        cmd.hide("everything")
        cmd.set_color("protein", [0.27, 0.61, 0.64])
        cmd.set_color("pocket", [0.12, 0.36, 0.41])
        cmd.set_color("carbon", [0.98, 0.53, 0.12])
        cmd.set_color("contour", [0.10, 0.17, 0.18])
        cmd.color("protein", "streptavidin")
        cmd.color("pocket", "byres (streptavidin within 4 of peptide)")
        cmd.show("surface", "streptavidin")
        cmd.color("carbon", "peptide and elem C")
        cmd.color("red", "peptide and elem O")
        cmd.color("blue", "peptide and elem N")
        cmd.show("sticks", "peptide")
        settings = {"stick_radius": 0.30, "orthoscopic": 1, "surface_quality": 1,
                    "antialias": 2, "specular": 0.12, "ambient": 0.50, "direct": 0.48,
                    "ray_shadows": 1, "depth_cue": 0, "ray_trace_fog": 0,
                    "ray_trace_mode": 1, "ray_trace_gain": 0.12, "ray_trace_color": "contour"}
        for key, value in settings.items():
            cmd.set(key, value)
        cmd.bg_color("white")
        def unit(v):
            return v / np.linalg.norm(v)
        tag = cmd.get_coords("peptide and name CA")
        protein = cmd.get_coords("streptavidin and name CA")
        forward = unit(tag.mean(axis=0) - protein.mean(axis=0))
        along = unit(tag[-1] - tag[0])
        right = unit(along - forward * along.dot(forward))
        up = unit(np.cross(forward, right))
        view = list(cmd.get_view())
        view[:9] = np.array([right, up, forward]).T.flatten().tolist()
        cmd.set_view(view)
        for stem, focus, buffer, height in [("pocket", "peptide", 4, 440), ("overview", "streptavidin", 1, 500)]:
            cmd.zoom(focus, buffer=buffer, complete=1)
            cmd.save(str(out / (stem + ".pse")))
            cmd.png(str(out / (stem + ".png")), width=700, height=height, ray=1)
        provenance = {"pdb": "1RSU", "coordinate_scope": "deposited asymmetric unit",
                      "source_sha256": digest, "pymol_version": cmd.get_version()[0],
                      "settings": settings, "receptor_author_chain": "B", "peptide_author_chain": "P",
                      "pocket_color_selection": "byres (streptavidin within 4 of peptide)"}
    assemble(out)
    (out / "figure.json").write_text(json.dumps(provenance, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True, help="New figure and session directory")
    args = parser.parse_args()
    try:
        render(args.out.resolve())
    except (ImportError, OSError, ValueError) as exc:
        parser.exit(2, f"Figure rendering failed: {exc}\n")
