"""Render the two S119 figures from the audit CSVs, with ReportLab 4.4.10."""
import argparse
import csv
from pathlib import Path
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor

INK, TEAL, GREY, PALE, RUST = "#132D41", "#00695D", "#485D6A", "#E1E9EC", "#A33C23"


def table(folder, name):
    with (folder / (name + ".csv")).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def canvas(path, height):
    c = Canvas(str(path), pagesize=(465, height), invariant=True, pageCompression=0)
    c.setTitle(path.stem)
    c.setAuthor("David Cartagena")
    return c


def label(c, x, y, s, size=9, color=INK, align=0, bold=False):
    c.setFont("Helvetica-Bold" if bold else "Helvetica", size)
    c.setFillColor(HexColor(color))
    (c.drawString, c.drawCentredString, c.drawRightString)[align](x, y, str(s))


def square(c, x, y, status):
    c.setFillColor(HexColor((PALE, TEAL, "#FFFFFF")[status]))
    c.setStrokeColor(HexColor(RUST))
    c.setLineWidth(.8)
    c.rect(x, y, 3.72, 7.6, fill=1, stroke=int(status == 2))


def certification(folder, dest, es):
    data = [v for v in table(folder, "fields") if v["extra"] == "1"]
    assert [int(r["field"]) for r in data] == [150, 178, 258]
    c = canvas(dest / "certification.pdf", 119)
    label(c, 4, 103, "Campo" if es else "Field", bold=True)
    label(c, 219, 103, "Cota menos error de E-CVFM (puntos porcentuales)" if es
          else "Bound minus E-CVFM error (percentage points)", align=1, bold=True)
    label(c, 460, 103, "Margen" if es else "Margin", bold=True, align=2)
    x = lambda a: 131 + 840 * a
    c.setFillColor(HexColor("#EDF6F4"))
    c.rect(x(0), 19, x(.312)-x(0), 77, fill=1, stroke=0)
    for t in (-.08, 0, .08, .16, .24, .32):
        c.setStrokeColor(HexColor(INK if t == 0 else "#CDDCDE"))
        c.setLineWidth(.85 if t == 0 else .6)
        c.line(x(t), 19, x(t), 96)
        label(c, x(t), 5, f"{t:.2f}" if t else "0", color=GREY, align=1)
    for j, r in enumerate(data):
        y = 83 - j*26
        a, b = [float(r[k]) - float(r["shifted"]) for k in ("dyadic", "lower")]
        label(c, 4, y-3, r["field"], bold=True)
        label(c, 460, y-3, f"{b:+.5f}", 9.3, TEAL, 2, True)
        c.setLineWidth(1.5)
        c.setStrokeColor(HexColor(GREY))
        c.line(x(a), y, x(b), y)
        c.setFillColor(HexColor("#FFFFFF"))
        c.circle(x(a), y, 3.7, stroke=1, fill=1)
        c.setFillColor(HexColor(TEAL))
        c.saveState()
        c.translate(x(b), y)
        c.rotate(45)
        c.rect(-3.5, -3.5, 7, 7, stroke=0, fill=1)
        c.restoreState()
    c.save()


def sensitivity(folder, dest, es):
    data = table(folder, "conditions")
    rows = table(folder, "sensitivity")
    desc = {"noise": ("Nominal", "Nominal"), "repeat": ("Second draw", "Segundo ruido"),
            "exact": ("Exact pair", "Ambas exactas"), "force": ("Exact force", "Fuerza exacta"),
            "force_noise": ("Noisy force", "Fuerza con ruido"), "strong": ("4× noise", "Ruido ×4"),
            "gap": ("No first 50 pc", "Sin 0-50 pc"), "hole": ("No 250-450 pc", "Sin 250-450 pc"),
            "random": ("Random loss", "Pérdida aleatoria"), "selection": ("Selection", "Selección")}
    c = canvas(dest / "sensitivity.pdf", 176)
    for x, s in ((154, "Capa doble" if es else "Paired layer"),
                 (313, "Capa simple" if es else "Single layer"), (407, "Total"),
                 (446, "Común" if es else "Shared")):
        label(c, x, 162, s, 8.8, INK, 1, True)
    label(c, 1, 162, "Datos" if es else "Inputs", 8.8, INK, bold=True)
    for j, r in enumerate(rows):
        y = 144 - j*13
        label(c, 1, y, desc[r["condition"]][es], 8.6, bold=j == 0)
        group = [v for v in data if v["condition"] == r["condition"]]
        assert [int(v["field"]) for v in group] == list(range(144,180))+list(range(252,288))
        assert sum(int(v["hit"]) for v in group) == int(r["hits"])
        for i, v in enumerate(group):
            x = 78 + i*4.25 + (6 if i>=36 else 0)
            square(c, x, y-.7, int(v["hit"]) if int(v["accepted"]) else 2)
        label(c, 407, y, r["hits"], 9, TEAL, 1, True)
        label(c, 446, y, r["overlap_nominal"], 9, INK, 1)
    for x, k, s in [(2, 1, ("Below minimum", "Bajo el mínimo")),
                    (158, 0, ("At or above minimum", "Igual o superior")),
                    (320, 2, ("Direct fit retained", "Se conserva el directo"))]:
        square(c, x, 4, k)
        label(c, x+10, 4, s[es], 8.7, GREY)
    c.save()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=Path(__file__).resolve().parent)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    for es, name in enumerate(("I", "I_es")):
        directory = args.out / name
        directory.mkdir(parents=True, exist_ok=True)
        certification(args.data, directory, es)
        sensitivity(args.data, directory, es)
