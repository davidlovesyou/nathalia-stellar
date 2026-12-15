"""Build the two README previews from the public S117 data with Matplotlib.

Run python evidence/preview.py from the checkout with Matplotlib installed.
The phase portrait uses simulated heights and velocities in Paper II. The
result panels use the paired scores checked in check.py.
"""

import csv
from pathlib import Path
from statistics import median

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.collections import LineCollection
from matplotlib.colors import to_rgb
from matplotlib.font_manager import FontProperties
from matplotlib.textpath import TextPath
from matplotlib.patches import PathPatch
from matplotlib.transforms import Affine2D
from functools import lru_cache
from scipy.ndimage import gaussian_filter
import numpy as np
import sys
from check import check

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent / "src"))
from nathalia_stellar._tidal_reference import epochs

INK = "#060F20"
WHITE = "#F5F8FC"
PALE = "#C0D2E3"
MINT = "#62EDCB"
GOLD = "#FFCD80"
BEFORE = "#9CAFC8"
BLUE = "#8FBFFF"

def read(filename):
    with (ROOT / filename).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def results():
    check()  # Verify hashes and scientific controls before drawing.
    fields = {(r["field"], r["method"]): float(r["e_out"]) for r in read("fields.csv")}
    exterior = [(fields[str(i), "network"], fields[str(i), "distilled"])
                for i in range(72, 288)]
    gap = [(float(r["weak"]), float(r["bridge"])) for r in read("pressure.csv")
           if r["selection"] == "uniform"]
    pulses = {(r["stream"], r["model"]): float(r["rms"]) for r in read("pulses.csv")
              if r["method"] == "DKD" and r["dt"] == "0.0625"}
    wins = [pulses[k, "partial"] < pulses[k, "omit"] for k in sorted({i for i, _ in pulses})]
    if (len(exterior), len(gap), len(wins)) != (216, 240, 48):
        raise ValueError("Unexpected sample size")
    return exterior, gap, wins


@lru_cache(maxsize=1)
def population():
    # The 49 snapshots at half-Myr intervals belong to the same simulation.
    # Particle matching here is only for illustration, never used in recovery.
    return np.array([(x, w) for x, w, _, _ in epochs("train", 1, False, False)])


def sky(ax, width, height):
    """Upper panel. Scaled height vs velocity, a density map with tracer paths."""
    points = population()
    x, w = points[-1]
    # Equal coordinate conventions in each export. Crop the tails at the frame.
    u = (.762 + .088*x)*width
    v = (.48 - .224*w)*height
    res = 1.4
    h, b = int(height*res), int(width*res)
    hist = np.histogram2d(v, u, bins=[h, b], range=((0, height), (0, width)))[0]
    density = gaussian_filter(hist, b*.008)
    density /= density.max()
    # Colors encode smoothed density on a nonlinear scale. The small details
    # are a second smoothing of the very same 24 Myr snapshot.
    dark = np.array(to_rgb(INK))
    star = density[:, :, None]
    rgb = (dark + star**.55 * [-.020, .245, .38]
           + star**1.3 * [.21, .425, .30]
           + star**2.4 * [1.16, .22, -.22]
           + star**6 * [.1,.23,.57] + gaussian_filter(hist, 1.2)[:, :, None]*[.09,.14,.16])
    fade = np.clip((np.arange(b)/b - .39)/.22, 0, 1)
    sky = dark + (np.clip(rgb,0,1)-dark)*fade[None,:,None]
    ax.imshow(sky, extent=(0,width,height,0), aspect="auto", origin="upper",
              interpolation="bilinear", zorder=0)

    rng = np.random.default_rng(31209)
    ids = rng.choice(len(x), 1470, replace=False)
    colors = np.array([to_rgb(c) for c in
                       ("#46c6fe","#c5fff2","#76ffd9","#309dea","#ff9950","#ffd791")])
    warm = rng.random(len(ids)) < .13
    hue = np.where(warm, 4+rng.integers(0,2,len(ids)), rng.integers(0,4,len(ids)))
    xy = points[:,:,ids].transpose(2,0,1).copy()
    xy[:,:,0] = (.762 + .088*xy[:,:,0])*width
    xy[:,:,1] = (.48 - .224*xy[:,:,1])*height
    segments = np.stack((xy[:,:-1], xy[:,1:]),axis=2).reshape(-1,2,2)
    age = np.linspace(.04,1,len(points)-1)**2.5
    alpha = (.045 + .25*rng.random(len(ids))**2 + warm*.40)[:,None]*age
    alpha *= np.clip((xy[:,1:,0]/width-.38)/.2,0,1)
    ax.add_collection(LineCollection(segments,linewidths=.68,capstyle="round",
                                    colors=np.repeat(colors[hue],len(age),axis=0),alpha=alpha.ravel()))
    mask = np.clip((u/width-.34)/.23,0,1)
    c = colors[rng.integers(0,4,len(u))]
    c[ids] = colors[hue]
    ax.scatter(u,v,c=c,s=.025+.87*rng.random(len(u))**7,
               alpha=mask*(.12+.50*rng.random(len(u))**3),lw=0)
    # A seeded sample of end points is highlighted for legibility.
    anchors = rng.choice(ids,390,replace=False)
    sized = 1.1+rng.pareto(1.4,len(anchors)).clip(0,12)
    for factor, opacity in [(36,.027),(11,.066),(3,.19),(1,.85),(.31,1.)]:
        ax.scatter(u[anchors],v[anchors],s=sized*factor,lw=0,
                   c=c[anchors] if factor>=1 else "#fffbea",alpha=mask[anchors]*opacity)
    ax.set(xlim=(0,width),ylim=(height,0))
    ax.set_axis_off()


def render(es, narrow, exterior, gap, wins):
    W,H,band = (600,591,222) if narrow else (1140,566,338)
    fig = plt.figure(figsize=(W/100,H/100),dpi=100,facecolor=INK)
    ax = fig.add_axes([0,1-band/H,1,band/H])
    sky(ax,W,band)
    page = fig.add_axes([0,0,1,1],xlim=(0,W),ylim=(H,0))
    page.set_axis_off()

    def label(x,y,s,px,color=WHITE,bold=False,align="left",maxwidth=None):
        l = page.text(x,y,s,fontsize=px*.72,color=color,ha=align,va="center",
                      weight="bold" if bold else "normal",family="DejaVu Sans")
        if maxwidth and l.get_window_extent(fig.canvas.get_renderer()).width>maxwidth:
            raise ValueError(f"Label too wide: {s}")

    def rule(x,y,w,h,c):
        page.add_patch(Rectangle((x,y),w,h,color=c,linewidth=0))

    def spaced(x,base,s,px,target,color):
        font=FontProperties(family="DejaVu Sans",weight="bold")
        letters=[TextPath((0,0),ch,prop=font,size=px) if ch!=" " else None for ch in s]
        widths=[l.get_extents().width if l else px*.42 for l in letters]
        tracking=(target-sum(widths))/(len(s)-1)
        for char,w in zip(letters,widths):
            if char is not None:
                shift=Affine2D().scale(1,-1).translate(x-char.get_extents().x0,base)
                page.add_patch(PathPatch(char,transform=shift+page.transData,color=color,lw=0))
            x+=w+tracking

    margin=25 if narrow else 44
    tw=281 if narrow else 465
    head="SIMULACIONES ESTELARES" if es else "STELLAR SIMULATIONS"
    rule(margin,24 if narrow else 40,24 if narrow else 38,2,GOLD)
    spaced(margin+(34 if narrow else 53),30 if narrow else 47,head,
           13 if narrow else 18,238 if narrow else 337,GOLD)
    fs=50 if narrow else 84
    spaced(margin,89 if narrow else 145,"NATHALIA",fs,tw,WHITE)
    spaced(margin,140 if narrow else 231,"STELLAR",fs,tw,MINT)
    subtitle="Gravedad y mareas estelares" if es else "Vertical gravity and stellar tides"
    label(margin,179 if narrow else 287,subtitle,18 if narrow else 27,PALE)
    rule(0,band,W,1.5,"#34506b")

    def pct(v):
        s=f"{v:.2f}"
        return s.replace(".",",")+" %" if es else s+"%"

    panels = [
        ("Más allá del ajuste" if es else "Beyond the fitted region",
         exterior, "Red neuronal", "Neural net", "Ecuación CVFM", "CVFM equation",MINT),
        ("200 pc sin observaciones" if es else "Across a 200 pc gap",
         gap, "Ajuste base", "Baseline", "Con presión", "With pressure",BLUE),
        ("Recuperación de la marea" if es else "Recovering the tide",
         None, None,None,None,None,GOLD)]
    for i,(title,pairs,before_es,before_en,after_es,after_en,c) in enumerate(panels):
        x=25 if narrow else 33+380*i
        y=band+123*i if narrow else band
        if i:
            if narrow:rule(x,y,550,1.25,"#263b51")
            else:rule(x-33,y+25,1.2,H-y-50,"#263b51")
        if narrow:
            label(x,y+27,title,19.5,c,True,maxwidth=338)
        else:
            label(x,y+35,title,19.5,c,True,maxwidth=325)
        if pairs:
            values=list(map(median,zip(*pairs,strict=True)))
            note=(("Error mediano · 800–1.200 pc" if es else "Median error · 800–1,200 pc") if i==0
                  else ("Error mediano · detección uniforme" if es else "Median error · uniform detection"))
            if narrow:
                label(x,y+60,note,16.5,PALE,maxwidth=314)
                count=sum(b<a for a,b in pairs)
                label(x,y+88,(f"Mejoró en {count} de {len(pairs)} campos" if es else
                              f"Improved in {count} of {len(pairs)} fields"),16,PALE,maxwidth=310)
            else:
                label(x,y+64,note,17.3,PALE,maxwidth=321)
            for j,(name,value) in enumerate(zip(
                    (before_es,after_es) if es else (before_en,after_en),values,strict=True)):
                dx=x+322 if narrow else x
                dy=y+(28+j*52 if narrow else 105+j*64)
                width=228 if narrow else 314
                label(dx,dy,name,16 if narrow else 19.5,WHITE,maxwidth=135 if narrow else 195)
                label(dx+width,dy,pct(value),21 if narrow else 27,c if j else PALE,
                      True,"right",99 if narrow else 122)
                rule(dx,dy+(15 if narrow else 21),width,9 if narrow else 11,"#1B3046")
                rule(dx,dy+(15 if narrow else 21),width*value/6.5,9 if narrow else 11,c if j else BEFORE)
        else:
            if narrow:
                label(x,y+60,"Pronósticos que mejoraron" if es else "Forecasts that improved",17,WHITE)
                label(x,y+88,"frente a omitir la marea" if es else "over omitting the tide",17,PALE)
                label(x+322,y+30,f"{sum(wins)} / {len(wins)}",29,c,True)
            else:
                label(x,y+64,"Frente a omitir la marea" if es else "Compared with omitting the tide",17.3,PALE)
                label(x,y+106,f"{sum(wins)} / {len(wins)}",36,WHITE,True)
                label(x,y+190,"Pronósticos con menor error" if es else "Forecasts with lower error",18.5,WHITE)
            for k,better in enumerate(wins):
                row,col=divmod(k,16)
                dx=x+(327+14.5*col if narrow else 6+20*col)
                dy=y+(63+16*row if narrow else 137+14*row)
                page.add_patch(plt.Circle((dx,dy),4.7, color=c if better else BEFORE,lw=0))
    filename="results"+(".es" if es else "")+(".narrow" if narrow else "")+".png"
    fig.savefig(ROOT.parent/"docs"/filename,dpi=160 if not narrow else 180,facecolor=INK)
    plt.close(fig)


if __name__=="__main__":
    data=results()
    for small in (False,True):
        for spanish in (False,True):
            render(spanish,small,*data)
