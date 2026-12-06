"""Build the seven Route B figures from frozen records and exact constructions."""
from pathlib import Path
from itertools import product
from statistics import NormalDist
import csv
import hashlib
import re
import sys

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Ellipse, Rectangle
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import ScalarFormatter, NullFormatter
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "Source_Data"
SI = ROOT / "Supplementary_Information_V4_Route_B_EN.md"
DERIVED = SOURCE / "Figure_Data"
if not SI.is_file():
    SI = DERIVED / "Supplementary_plot_tables.md"
INK, BLUE, TEAL, WARM, GRAY, PALE = (
    "#222D36", "#49667F", "#087C78", "#A85325", "#81909B", "#DDE4E7"
)
TINT = "#F7EDE6"
MM = 1 / 25.4
mpl.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "DejaVu Sans"],
    "font.size": 8, "axes.titlesize": 8.8, "axes.titleweight": "semibold",
    "text.color": INK, "axes.labelcolor": INK, "axes.edgecolor": GRAY,
    "axes.linewidth": 1, "axes.spines.right": False, "axes.spines.top": False,
    "xtick.color": INK, "ytick.color": INK, "xtick.labelsize": 7.6,
    "ytick.labelsize": 7.6, "lines.linewidth": 1.45, "legend.frameon": False,
    "legend.fontsize": 7.5, "pdf.fonttype": 42, "svg.fonttype": "none",
    "figure.facecolor": "white", "savefig.facecolor": "white",
})

def tsv(name):
    with (SOURCE / name).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))

def si_rows(token):
    block = next(b for b in re.split(r"\n(?=#{2,3} )", SI.read_text(encoding="utf-8-sig"))
                 if b.startswith((f"## {token}", f"### {token}")))
    return [tuple(cell.replace("**", "").strip() for cell in line.strip("|").split("|"))
            for line in block.splitlines() if line.startswith("|")
            and not line.startswith(("| :", "|:"))][1:]

def export(name, headers, rows):
    DERIVED.mkdir(exist_ok=True)
    with (DERIVED / (name + ".tsv")).open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(headers.split())
        writer.writerows(rows)

def figure(height):
    return plt.figure(figsize=(180 * MM, height * MM))

def area(fig, x, y, w, h, title=None, letter=None, blank=False):
    """Place a panel on the physical-width grid, using unequal spans."""
    grid = fig.add_gridspec(1, 1, left=x, bottom=y, right=x+w, top=y+h)
    ax = fig.add_subplot(grid[0])
    ax.tick_params(length=2.7, width=1, pad=2.7)
    if title:
        text = f"{letter}   {title}" if letter else title
        ax.set_title(text, loc="left", pad=7)
    if blank:
        ax.set(xlim=(0,1), ylim=(0,1))
        ax.set_axis_off()
    return ax

def label(ax, x, y, text, **kwargs):
    ax.text(x, y, text, transform=ax.transAxes, **kwargs)

def zero(ax, axis="x"):
    (ax.axvline if axis == "x" else ax.axhline)(0, color=GRAY, linewidth=1, linestyle=":")

def point(ax, x, y, color=TEAL, marker="o", hollow=False, size=23):
    ax.scatter(x, y, marker=marker, s=size, facecolor="white" if hollow else color,
               edgecolor=color, linewidth=1, zorder=4)

def note(ax, xy, xytext, text, color=INK, **kwargs):
    ax.annotate(text, xy, xytext, fontsize=7.6, color=color, va="center",
                arrowprops={"arrowstyle": "-", "color": color, "lw": 1,
                            "shrinkA": 2, "shrinkB": 3}, **kwargs)

def key(color, marker, name, hollow=False):
    return Line2D([], [], color=color, marker=marker, mfc="white" if hollow else color,
                  ms=4.2, ls="", label=name)

def interval(ax, x, y, lo, hi, color=TEAL):
    ax.errorbar(x, y, xerr=[[x-lo], [hi-x]], color=color, fmt="o", ms=3.6, lw=1.2,
                capsize=2.2, zorder=4)

def finish(fig, name):
    fig.canvas.draw()
    destination = ROOT / "Figures"
    destination.mkdir(exist_ok=True)
    fig.savefig(destination / f"{name}.pdf")
    fig.savefig(destination / f"{name}.svg")
    fig.savefig(destination / f"{name}.png", dpi=600)
    fig.savefig(destination / f"{name}.tiff", dpi=600, pil_kwargs={"compression":"tiff_lzw"})
    plt.close(fig)
    print(name, flush=True)

def bounds(p, q):
    d = np.sqrt(p*(1-p)*q*(1-q))
    return ((max(0,p+q-1)-p*q)/d, (min(p,q)-p*q)/d, np.sqrt(q*(1-q)/(p*(1-p))))

def coefficient_curves(r, s, means, se, m):
    z = NormalDist().inv_cdf(1-.05/(2*m))
    def mapping(u, v):
        return np.array([(u-r*s*v)/(1-r*r), (v-r*u/s)/(1-r*r)])
    curves = np.array([mapping(*corner) for corner in product(*zip(means-z*se, means+z*se))])
    return mapping(*means), curves.min(0), curves.max(0)

def coefficient_ranges(lo, hi, scale, means, se, z):
    """Find the full coefficient range over r and the marginal-box vertices."""
    values = [[], []]
    for x, y in product(*zip(means-z*se, means+z*se)):
        for i, (a, b) in enumerate([(x,-scale*y),(y,-x/scale)]):
            stationary = np.roots([b,2*a,b]) if b else [0]
            candidates = [lo,hi,*[float(r.real) for r in stationary
                                  if abs(r.imag)<1e-12 and lo<r.real<hi]]
            values[i].extend((a+b*r)/(1-r*r) for r in candidates)
    return [(min(a),max(a)) for a in values]

def geometry():
    fig = figure(128)
    a = area(fig,.04,.45,.27,.45,"Two haplotype configurations","a",True)
    b = area(fig,.44,.47,.52,.43,"Two directions over the same LD interval","b")
    c = area(fig,.05,.11,.44,.20,"Keep the set for a direction","c")
    d = area(fig,.58,.055,.38,.25,"Constrain a matrix for a workflow","d",True)
    p, q = .10, .25
    lo, hi, s = bounds(p,q)
    counts = [(0,10,25,65),(10,0,15,75)]
    export("fig1_haplotypes","q r both A_only B_only neither",
           [(0,lo,*counts[0]),(p,hi,*counts[1])])
    label(a,0,.98,"Fixed frequencies  ·  A 0.10, B 0.25",va="top")
    bar_colors = [TEAL,BLUE,"#BBC9D2",PALE]
    for yy, row, title in zip([.70,.45],counts,["No co-occurrence", "Maximum co-occurrence"]):
        label(a,0,yy+.16,title,va="bottom")
        left = 0
        for j,n in enumerate(row):
            if n:
                a.add_patch(Rectangle((left/100,yy),n/100,.13,facecolor=bar_colors[j],
                                      edgecolor="white",lw=1))
                if j in (1,2):
                    for x0 in np.linspace((left+.8)/100,(left+n-1.6)/100,3 if j==1 else 6):
                        a.plot([x0,x0+.008],[yy+.014,yy+(.037 if j==1 else .014)],
                               lw=1,color="white" if j==1 else BLUE,solid_capstyle="round")
                label(a,(left+n/2)/100,yy+.065,str(n),ha="center",va="center",
                      color="white" if j<2 else INK,fontsize=7.5,
                      bbox={"fc":bar_colors[j],"ec":"none","pad":.42})
            left += n
    for j,name in enumerate(["Both","A only","B only","Neither"]):
        x,y = (j%2)*.51,.343-(j//2)*.095
        a.add_patch(Rectangle((x,y-.017),.05,.035,facecolor=bar_colors[j],
                              edgecolor=BLUE,lw=1))
        if j in (1,2):
            for x0 in [x+.013,x+.028]:
                a.plot([x0,x0+.009],[y-.010,y+(.007 if j==1 else -.010)],lw=1,
                       color="white" if j==1 else BLUE,solid_capstyle="round")
        label(a,x+.075,y,name,va="center",fontsize=7.5)
    a.plot([.03,.97],[.09,.09],color=INK,lw=1)
    a.scatter([.03,.265,.97],[.09]*3,c=[INK,BLUE,INK],s=13,zorder=3)
    for x,txt,align in [(.03,"−.192","left"),(.265,"0","center"),(.97,"+.577","right")]:
        label(a,x,.03,txt,ha=align,fontsize=7.5)
    label(a,.265,-.05,"Independence",ha="center",fontsize=7.5)
    label(a,.97,-.05,"Feasible r",ha="right",fontsize=7.5)

    r = np.linspace(lo,hi,1201)
    means,se = np.array([.30,.75]),np.array([.04,.05])
    fit,l,h = coefficient_curves(r,s,means,se,2)
    z = NormalDist().inv_cdf(.9875)
    touch = (.30-z*.04)/(s*(.75+z*.05))
    cross = .30/(s*.75)
    assert np.allclose([lo,hi,z,touch,cross],[-.19245009,.57735027,2.24140273,.169047,.277128],atol=8e-7)
    assert np.allclose(coefficient_curves(np.array([0]),s,means,se,2)[0][:,0],means)
    export("fig1_envelope","r theta1 lo1 hi1 theta2 lo2 hi2",zip(r,fit[0],l[0],h[0],fit[1],l[1],h[1]))
    export("fig1_roots","event r z",[("box_contact",touch,z),("point_crossing",cross,z)])
    zero(b,"y")
    b.vlines(0,0,1.23,color=GRAY,linestyle=':',linewidth=1)
    for edge in [lo,hi]:
        b.axvline(edge,color=GRAY,lw=1)
    for i,col in [(0,WARM),(1,TEAL)]:
        b.fill_between(r,l[i],h[i],color=col,alpha=.17,lw=0)
        b.plot(r,fit[i],color=col,ls="-" if i else "--")
    point(b,touch,0,WARM,"o",True,19)
    point(b,cross,0,WARM,"D",False,19)
    note(b,(touch,0),(-.15,-.40),"Envelope reaches 0",WARM)
    note(b,(cross,0),(.23,-.65),"Point estimate crosses 0",WARM)
    b.text(-.15,.92,"Variant 2",color=TEAL,fontsize=8.4)
    b.text(-.15,.56,"Variant 1",color=WARM,fontsize=8.4)
    b.set(xlim=(-.21,.596),ylim=(-.83,1.23),xticks=[lo,0,.2,.4,hi],
          xticklabels=["−.192","0",".2",".4",".577"],xlabel="Signed LD correlation",
          ylabel="Conditional coefficient")
    assert l[1].min()>0 and l[0].min()<0<h[0].max()
    zero(c)
    ranges = coefficient_ranges(lo,hi,s,means,se,z)
    assert np.allclose(ranges,[(-.76207,.65332),(.60796,1.16690)],atol=.00006)
    export("fig1_ranges","variant infimum supremum",[(i+1,*rr) for i,rr in enumerate(ranges)])
    for i,(col,caption) in enumerate([(WARM,"Unresolved"),(TEAL,"Positive")]):
        c.plot(ranges[i],[i]*2,c=col,lw=2,ls="--" if i==0 else "-")
        c.plot(ranges[i],[i]*2,ls="",marker="|",c=col,ms=8)
        c.text(1.20,i,caption,va="center",color=col,fontsize=7.6)
    c.set(ylim=(-.55,1.55),xlim=(-.83,1.85),xticks=[-.75,0,.50,1.00],
          xticklabels=["−0.75","0","0.50","1.00"],
          xlabel="Possible conditional coefficient",yticks=[0,1],yticklabels=["V1","V2"])
    d.add_patch(Ellipse((.34,.55),.56,.48,facecolor="#E5F0EE",edgecolor=TEAL,lw=1))
    label(d,.29,.55,r"$\mathcal{C}_0(p)$",ha="center",va="center",fontsize=10,color=TEAL)
    point(d,.89,.55,BLUE,"s",True,27)
    point(d,.62,.55,TEAL,"s",False,24)
    d.annotate("",(.65,.55),(.85,.55),arrowprops={"arrowstyle":"->","lw":1,"color":BLUE})
    label(d,.98,.75,"External LD example",ha="right",color=BLUE)
    label(d,.01,.23,"Constraint set, schematic slice",fontsize=7.5)
    label(d,.01,.03,"Constrained point input  →  evaluate the task",fontsize=7.5)
    finish(fig,"Figure_1_Frequency_information")

def propagation():
    fig = figure(163)
    a = area(fig,.044,.57,.29,.35,"The null–null edge moves","a",True)
    b1 = area(fig,.465,.755,.49,.175,"One discrepancy, two losses","b")
    b2 = area(fig,.465,.55,.49,.137)
    c = area(fig,.044,.281,.24,.145,"Nested windows, fixed signals","c",True)
    cr = area(fig,.365,.257,.225,.163)
    cf = area(fig,.713,.257,.243,.163)
    d = area(fig,.044,.024,.91,.152,"Separate the input change from the return choice","d",True)
    coords = np.array([[.13,.69],[.87,.69],[.50,.31]])
    for i,j,name,col,offset in [(0,1,"0.50 → 1/3",WARM,.09),(0,2,"0.20",GRAY,-.13),(1,2,"0.20",GRAY,-.13)]:
        xy = coords[[i,j]]
        a.plot(*xy.T,color=col,lw=2.2 if i==0 and j==1 else 1.15)
        x,y = xy.mean(0)
        label(a,x,y+offset,name,color=col,ha="center")
    for i,(x,y) in enumerate(coords):
        point(a,x,y,TEAL if i==2 else INK,"o",i!=2,170)
        label(a,x+(0 if i==2 else [-.09,.09][i]),y+(.13 if i==2 else 0),str(i+1),
              ha="center",va="center",color=TEAL if i==2 else INK,fontsize=8)
    label(a,.50,.90,r"Target $I_3$  ·  Signal on variant 3",ha="center")
    label(a,.50,.12,r"$D=(I_3-R)b^*=(-.2,-.2,0)$",ha="center",fontsize=8.5)
    label(a,.50,.015,r"$\|D\|_2=0.28284$ at every $t$",ha="center",fontsize=8)
    t = np.linspace(1/3,.5,401)
    truth = np.array([0.,0.,1.])
    rows = []
    for u in t:
        R = np.array([[1,u,.2],[u,1,.2],[.2,.2,1]])
        D = (np.eye(3)-R)@truth
        bhat = np.linalg.solve(R,truth)
        em,eb = np.linalg.norm(R-np.eye(3)),np.linalg.norm(bhat-truth)
        eig = np.linalg.eigvalsh(R)[0]
        assert eig>0 and np.allclose(D,[-.2,-.2,0]) and np.allclose(bhat-truth,np.linalg.solve(R,D))
        assert np.allclose([em,eb],[np.sqrt(2*(u*u+.08)),np.sqrt(.0864)/(u+.92)])
        rows.append((u,em,eb,*D,np.linalg.norm(D),*bhat,eig))
    for i,j,v in [(0,1,1/3),(0,2,.2),(1,2,.2)]:
        p = [.1,.5,.3]
        l,h,_ = bounds(p[i],p[j])
        assert l<0<h and l<=v<=h+1e-14
    columns = "t matrix_F coefficient_L2 D1 D2 D3 D_L2 beta1 beta2 beta3 lambda_min"
    export("fig6_exact_slice",columns,rows)
    export("fig6_endpoints","input "+columns,[("raw",*rows[-1]),("exact_projection",*rows[0])])
    for ax,col,idx,yname,limits in [
        (b1,TEAL,1,"Matrix error\n(Frobenius)",(.588,.849)),
        (b2,WARM,2,"Coefficient error\n(Euclidean)",(.201,.242)),
    ]:
        z = np.array(rows)[:,idx]
        ax.plot(t,z,color=col,ls="-" if idx==1 else "--",lw=1.7)
        point(ax,[t[0],t[-1]],[z[0],z[-1]],col,"o",False,20)
        for j,edge in enumerate([t[0],t[-1]]):
            ax.axvline(edge,color=PALE,lw=1)
            dy = (-.013,.019)[j] if idx==1 else (.0032,.007)[j]
            ax.text(edge+(.004 if j==0 else -.004),z[[0,-1][j]]+dy,f"{z[[0,-1][j]]:.4f}",color=col,
                    ha="right" if j==0 else "left",va="center")
        ax.set(xlim=(.508,.326),ylim=limits,xticks=[.5,1/3],ylabel=yname)
    b1.tick_params(labelbottom=False)
    b1.set_yticks([.60,.70,.80])
    b2.set_yticks([.205,.22,.235])
    b2.set_xticklabels(["0.50  Raw reference","1/3  Exact projection"])
    for tag,align in zip(b2.get_xticklabels(),["left","right"]):
        tag.set_ha(align)
    b2.set_xlabel(r"LD edge $t$  ·  raw to projection →",labelpad=2)
    label(b1,.49,-.20,r"$D$ stays fixed; $R^{-1}D$ changes",ha="center",fontsize=7.6)

    complete = [x for x in tsv("paired_official.tsv") if x["comparison"]=="practical_vs_raw"]
    match = [x for x in tsv("matched_recall.tsv") if x["comparison"]=="practical_vs_raw" and x["goal"]=="primary"]
    assert len(complete)==len(match)==3
    for i,(row,scored) in enumerate(zip(complete,match)):
        assert row["k"]==scored["k"] and row["blocks"]==scored["blocks"]=="16"
        assert row["true_n"]==scored["true_n"]=="64" and scored["matched"]=="26"
        y = .79-i*.29
        span = [.33,.53,.78][i]
        c.add_patch(Rectangle((.48-span/2,y-.072),span,.144,facecolor="#E8EEF0",edgecolor=BLUE,lw=1))
        point(c,[.41,.55],[y,y],TEAL,"D",False,13)
        label(c,1.06,y,row["k"],va="center",ha="right",fontsize=7.5)
        for ax,r,ks,color in [(cr,row,("delta_U","delta_U_lo","delta_U_hi"),TEAL),
                               (cf,scored,("delta_FP","delta_lo","delta_hi"),WARM)]:
            interval(ax,*[float(r[ks[0]]),i,float(r[ks[1]]),float(r[ks[2]])],color)
        cr.text(10.1,i,f'{row["left_U"]}→{row["right_U"]}',ha="right",va="center",fontsize=7.5)
        cf.text(6.75,i,f'{scored["left_FP"]}→{scored["right_FP"]}',ha="right",va="center",fontsize=7.5)
    label(c,0,.018,"Window sizes, schematic",fontsize=7.5)
    for ax,title,xlim,ticks in [(cr,"Full recovered  /  64",(-1.4,10.5),[0,2,4,6]),
                                 (cf,"False sets at 26 / 64",(-4.5,7.10),[-4,-2,0,2,4])]:
        zero(ax)
        ax.set_title(title,loc="left",pad=7)
        ax.set(ylim=(2.55,-.55),xlim=xlim,xticks=ticks,yticks=[],xlabel="Projection − raw (count)")
        ax.spines["left"].set_visible(False)
    rows = [r for r in tsv("policy_paths.tsv") if r["arm"]=="practical" and r["state"]=="all" and r["k"]=="200"]
    fst = next(r for r in rows if r["contrast"]=="input_at_raw_policy")
    snd = next(r for r in rows if r["contrast"]=="return_at_projected")
    vals = [int(fst["FP_before"]),int(fst["FP_after"]),int(snd["FP_after"])]
    assert vals==[9,8,10] and fst["blocks"]==snd["blocks"]=="15" and snd["delta_U"]=="4"
    recovered = [int(fst["U_before"]),int(fst["U_after"]),int(snd["U_after"])]
    assert recovered==[41,41,45] and fst["U_after"]==snd["U_before"]
    for x,txt,col,n,u in zip([.105,.50,.89],["Raw fit\nRaw official return","Projected fit\nRaw return choice",
            "Same projected fit\nOwn official return"],[BLUE,TEAL,WARM],vals,recovered):
        label(d,x,.91,txt,ha="center",va="top",color=col)
        label(d,x,.34,f"{n} false sets",ha="center",va="center",weight="bold",fontsize=9)
        label(d,x,.17,f"{u}/60 recovered",ha="center",va="center",fontsize=7.5)
    for x,txt in [(.30,"Change input"),(.70,"Change return")]:
        d.annotate("",(x+.075,.58),(x-.075,.58),arrowprops={"arrowstyle":"->","color":GRAY,"lw":1})
        label(d,x,.67,txt,ha="center",fontsize=7.5)
    label(d,.105,.015,"K200 · 15 blocks · 60 signals",ha="center",fontsize=7.5)
    assert tuple(float(snd[key]) for key in ("U_lo","U_hi","delta_FP","FP_lo","FP_hi"))==(1,7,2,0,5)
    label(d,.57,-.028,"+4 recovered [+1, +7]",ha="center",color=TEAL,fontsize=7.5)
    label(d,.84,-.028,"+2 false sets [0, +5]",ha="center",color=WARM,fontsize=7.5)
    finish(fig,"Figure_6_Error_propagation_and_return")

def benchmark():
    fig = figure(163)
    a = area(fig,.045,.702,.36,.229,"What each constraint changes","a",True)
    b = area(fig,.515,.695,.335,.24,"Distance to finite target","b")
    ca = area(fig,.24,.488,.27,.101,"Paired recall change","c")
    cb = area(fig,.593,.488,.286,.101,"Pooled false-CS proportion")
    d = area(fig,.108,.108,.475,.259,"Held-out ranked outputs","d")
    e = area(fig,.636,.094,.327,.271,"Burden at 139 / 232","e",True)
    legacy = si_rows("Supplementary Table S7.")
    assert any("PSD" in "|".join(row) for row in legacy)
    si_tail = SI.read_text(encoding="utf-8-sig").split("## Supplementary Table S7.")[1].split("\n## ")[0]
    assert "129/200" in si_tail and "33/200" in si_tail and "350/350" in si_tail
    label(a,0,.97,"PSD only",weight="bold",va="top")
    label(a,0,.82,"Sample correlation already PSD.\nLegacy SuSiE v0.14.2, raw and PSD only:\n297/400 recovered · 148 false sets · 9 failures",
          va="top",fontsize=7.5,linespacing=1.28)
    label(a,0,.43,"Frequency clipping only",weight="bold",va="top")
    a.barh(.287,.79,height=.10,color="#ECD3C4",align="center")
    a.barh(.287,.79*33/129,height=.10,color=WARM,align="center")
    label(a,0,.157,"33/200 below $-10^{-8}$  ·  129/200 negative",fontsize=7.5)
    label(a,0,.01,"Frequency + PSD",weight="bold",va="bottom")
    label(a,.52,.01,"0 / 200 below $-10^{-8}$",color=TEAL,va="bottom",fontsize=7.5)

    geo = tsv("Chr22_finite_target_distances.tsv")
    x,y = [np.array([float(r[field]) for r in geo]) for field in ("raw_e_F","proj_e_F")]
    assert len(x)==200 and sum(y<x)==182 and sum(y>x)==18
    top = max(x.max(),y.max())*1.04
    b.plot([0,top],[0,top],color=GRAY,lw=1,ls="--")
    for mask,col,hollow in [(y<x,TEAL,False),(y>x,WARM,True)]:
        b.scatter(x[mask],y[mask],facecolors="none" if hollow else col,edgecolors=col,
                  s=12,alpha=.79,linewidth=.95,zorder=3)
    b.set(xlim=(0,top),ylim=(0,top),xlabel="Raw Frobenius error",ylabel="Solver Frobenius error")
    b.set_aspect("equal",adjustable="box",anchor="W")
    fig.text(.785,.91,"182 / 200 lower",color=TEAL,va="top",fontsize=7.8)
    fig.text(.785,.858,"18 / 200 higher",color=WARM,va="top",fontsize=7.8)
    fig.text(.785,.793,"Haplotype controls\n350 / 350 lower\n(separate design)",va="top",fontsize=7.5)

    labels = ["SuSiE-RSS v2.0.0","CARMA v1.0, seeded","RSparsePro v1.0.0","SuSiE-rRSS v2.0.0"]
    s17 = si_rows("Supplementary Table S7.")
    effects = []
    for i,(engine,needle) in enumerate(zip(labels,["SuSiE + Fréchet","CARMA + Fréchet",
                                                 "RSparsePro + Fréchet","SuSiE-rRSS + Fréchet"])):
        row = next(r for r in s17 if needle in r[0])
        v = [float(n.replace("−","-")) for n in re.findall(r"[+−-]?\d+\.\d+",row[-1])]
        assert len(v)==6
        effects.append((engine,*v))
        interval(ca,v[0],i,v[1],v[2],TEAL)
        interval(cb,v[3],i,v[4],v[5],WARM)
    export("fig5_engine_contrasts","engine recall_pp recall_lo recall_hi false_pp false_lo false_hi",effects)
    for ax,lims,ticks,ylabels in [(ca,(-1.3,18.4),[0,5,10,15],labels),
                                   (cb,(-18,3.8),[-15,-10,-5,0],[])]:
        zero(ax)
        ax.set(xlim=lims,xticks=ticks,ylim=(3.6,-.6),yticks=range(4) if ylabels else [],xlabel="Projection − raw (pp)")
        if ylabels:
            ax.set_yticklabels(ylabels)
        ax.spines["left"].set_visible(False)
    label(cb,1.04,.15,"rRSS false\nsets 55→57\nfallback 29→7",fontsize=7.5,va="center")

    hold = {r["arm"]:r for r in tsv("U0_holdout_139.tsv")}
    scored = tsv("Holdout_ranked_paths_all_arms.tsv")
    burden = {r["arm"]:r for r in tsv("Holdout_matched_candidates_all_arms.tsv") if r["recovered"]=="139"}
    styles = [
        ("raw","Standard raw",GRAY,"-"),("shrink","Ledoit–Wolf",BLUE,"--"),
        ("projection","Frequency projection",TEAL,"-"),("robust","rRSS raw",INK,"-."),
        ("robust_projection","rRSS projected",TEAL,":")
    ]
    assert [int(hold[k]["matched_false_cs"]) for k in hold]==[50,47,43,32,31,21,22]
    shown_paths = {k for k,_,_,_ in styles}
    assert {r["arm"] for r in scored}==set(hold)==set(burden) and len(shown_paths)==5
    d.axvline(139,color=GRAY,lw=1,ls=":")
    d.text(137,59.5,"139/232 (59.9%)",ha="right",va="center",fontsize=7.5,color=BLUE)
    for k,n,col,ls in styles:
        path = [(int(r["prefix"]),int(r["recovered"]),int(r["false_sets"])) for r in scored if r["arm"]==k]
        assert np.all(np.diff(np.array(path),axis=0)>=0)
        j,u,f = next(t for t in path if t[1]>=139)
        assert u==139 and f==int(hold[k]["matched_false_cs"])==int(burden[k]["false_sets"])
        assert (path[-1][1],path[-1][2])==(int(hold[k]["all_U"]),int(hold[k]["all_FP"]))
        d.plot([p[1] for p in path],[p[2] for p in path],c=col,ls=ls,lw=1.55,label=n)
        point(d,139,f,col,"o",False,14)
    for k in ["s_rss","s_rss_proj"]:
        point(d,139,int(hold[k]["matched_false_cs"]),INK,"D",True,25)
    d.set(xlim=(0,198),ylim=(0,65),xticks=[0,50,100,139,190],yticks=[0,15,30,45,60],
          xlabel="Simulated signals recovered (of 232)",ylabel="False credible sets")
    d.legend(loc="upper left",fontsize=7.5,handlelength=2.08,borderaxespad=.3,labelspacing=.26)
    label(e,.0,.92,"Workflow",weight="bold",fontsize=7.4)
    label(e,.70,.92,"False sets",weight="bold",fontsize=7.4,ha="right")
    label(e,.99,.92,"Distinct\ncandidates",weight="bold",fontsize=7.4,ha="right",va="center")
    label(e,.00,.809,"STANDARD",color=BLUE,fontsize=7.1,weight="bold")
    e.plot([0,1],[.796,.796],color=PALE,lw=.75)
    label(e,.00,.345,"MISMATCH-AWARE",color=BLUE,fontsize=7.1,weight="bold")
    e.plot([0,1],[.333,.333],color=PALE,lw=.75)
    for i,(k,n) in enumerate([("raw","Standard raw"),("shrink","Ledoit–Wolf"),("s_rss","Null shrinkage"),
                              ("projection","Frequency projection"),("s_rss_proj","Projection + null"),
                              ("robust","rRSS raw"),("robust_projection","rRSS projected")]):
        y0 = .745-.082*i if i<5 else .285-.076*(i-5)
        col = TEAL if k=="projection" else INK
        if k=="projection":
            e.add_patch(Rectangle((0,y0-.039),1,.077,color="#E5F0EE",lw=0))
        label(e,.0,y0,n,color=col,va="center",fontsize=7.5)
        label(e,.70,y0,hold[k]["matched_false_cs"],ha="right",va="center",color=col)
        label(e,.99,y0,burden[k]["distinct_locus_candidates"] if k in burden else "NA",
              ha="right",va="center",color=col)
    ci = tsv("Holdout_paired_intervals.tsv")
    assert [(int(r["point"]),int(r["lower"]),int(r["upper"])) for r in ci]==[(-15,-28,-6),(-11,-23,-2),(1,-7,6)]
    label(e,0,.115,"Projection − LW: −15 [−28, −6]",fontsize=7.5,color=TEAL)
    label(e,0,.025,"Projection − null: −11 [−23, −2]",fontsize=7.5,color=TEAL)
    export("fig5_matched_points","arm recovered total false_sets total_sets path_plotted distinct_locus_candidates",
           [(k,r["matched_true"],r["total_true"],r["matched_false_cs"],r["matched_total_cs"],k in shown_paths,
             burden[k]["distinct_locus_candidates"] if k in burden else "NA") for k,r in hold.items()])
    finish(fig,"Figure_5_Projection_and_benchmark")

def controls():
    fig = figure(150)
    a = area(fig,.179,.574,.318,.347,"Direction decisions across 12 settings","a")
    n = area(fig,.512,.574,.104,.347,blank=True)
    b = area(fig,.641,.574,.315,.347)
    c = area(fig,.227,.107,.278,.284,"Diagnostic flags","b")
    d = area(fig,.613,.105,.239,.287,"Some discrepancies fall with panel size","c")
    direction = si_rows("Supplementary Table S1.")
    assert len(direction)==12 and [float(r[7]) for r in direction].count(.25)==1
    y = np.arange(12)+(np.arange(12)//4)*.65
    labs = ["Null","Single","Weak boundary","Concordant dual"]*3
    exact = tsv("Direction_simulation_exact_counts.tsv")
    assert len(exact)==12
    direction_rows = []
    for i,(reported,record) in enumerate(zip(direction,exact)):
        counts = [int(record[key]) for key in ("pt_C","pt_E","g2_C","g2_E")]
        pct = [100*counts[0]/800,100*counts[2]/800,float(record["pt_pair_err_pct"]),
               float(record["g2_pair_err_pct"])]
        assert np.allclose(pct,[float(reported[j]) for j in (2,5,4,7)],atol=.051)
        direction_rows.append((record["model"],record["arch"],400,800,*counts,*pct))
    export("fig2_direction","model architecture draws coefficients point_C point_E box_C box_E "
           "point_retained_pct box_retained_pct point_pair_error_pct box_pair_error_pct",direction_rows)
    for ax,raw,box in [(a,4,7),(b,2,5)]:
        for yy,row in zip(y,direction):
            u,v = float(row[raw]),float(row[box])
            ax.plot([u,v],[yy,yy],color=PALE,lw=1.2,zorder=1)
            point(ax,u,yy,BLUE,"s",True,24)
            point(ax,v,yy,TEAL,"o",False,18)
        for yy in [3.8,8.47]:
            ax.axhline(yy,color=PALE,lw=1)
        ax.set(xlim=(-4,105),xticks=[0,25,50,75,100],ylim=(y[-1]+.63,-.54))
    a.set(yticks=y,yticklabels=labs,xlabel="Pair false declarations (%)  ·  400 draws per row")
    b.set(yticks=[],xlabel="Directions retained (%)  ·  800 per row")
    b.spines["left"].set_visible(False)
    for i,model in enumerate(["OLS","5-PC","LMM"]):
        a.text(-.46,float(np.mean(y[i*4:i*4+4])),model,transform=a.get_yaxis_transform(),
               ha="center",va="center",rotation=90,weight="bold",fontsize=7.6)
    for yy,row in zip(y,direction):
        n.text(.5,yy,"1/400" if float(row[7]) else "0/400",ha="center",va="center",
               fontsize=7.5,color=WARM if float(row[7]) else GRAY,
               weight="bold" if float(row[7]) else "normal")
    n.set_ylim(y[-1]+.63,-.54)
    label(n,.50,1.02,"Box errors",ha="center",fontsize=7.7)
    b.legend(handles=[key(BLUE,"s","Point only",True),key(TEAL,"o","Marginal box")],
             loc="lower right",bbox_to_anchor=(1,1.015),ncol=2,borderaxespad=0,
             handletextpad=.20,columnspacing=.7)
    qc = si_rows("S2a.")
    vals = np.array([[float(x.strip("%")) if x!="—" else np.nan for x in r[3:8]] for r in qc])
    assert vals.shape==(5,5) and vals[:,0].tolist()==[0,100,100,100,0]
    rows = ["Matched haplotype","Finite diploid","Separate draw, same pop.",
            "Subpop., out of bounds","Subpop., in bounds"]
    columns = ["Raw\nbound","GCTA\n0.20","GCTA\n0.05","SLALOM","Kriging"]
    export("fig2_qc","regime windows raw_flags gcta20_flags gcta05_flags slalom_flags kriging_flags",
           [(r,100,*[int(x) if np.isfinite(x) else "NA" for x in v]) for r,v in zip(rows,vals)])
    cmap = LinearSegmentedColormap.from_list("flags",["#F5F7F8","#49667F"])
    c.set(xlim=(-.5,4.5),ylim=(4.5,-.5))
    c.set(yticks=range(5),yticklabels=rows,xticks=range(5),xticklabels=columns)
    c.tick_params(length=0,axis="both",labelsize=7.1)
    for i,j in product(range(5),range(5)):
        v=vals[i,j]
        color=cmap(v/100) if np.isfinite(v) else "#F5F5F5"
        c.add_patch(Rectangle((j-.5,i-.5),1,1,facecolor=color,edgecolor="white",lw=1))
        c.text(j,i,f"{v:.0f}" if np.isfinite(v) else "—",ha="center",va="center",
               color="white" if vals[i,j]>=73 else INK,fontsize=7.5)
    c.spines[:].set_visible(False)
    label(c,-.73,-.235,"Windows flagged (%)  ·  100 per regime",fontsize=7.5)
    label(c,-.73,-.315,"Raw flags can reflect sampling. Z checks also flag in-bound cases.",fontsize=7.5)
    nr = [250,500,1000,2500]
    scale = si_rows("S2c.")
    assert len(scale)==4 and all(len(r)==5 for r in scale)
    export("fig2_reference_size","regime Nref raw_exceedance_pct",
           [(r[0],n0,float(f)) for r in scale for n0,f in zip(nr,r[1:])])
    for row,lab,col,mk,ls,dy in zip(scale,["Rare same pop.  5.8","Rare subpop.  13.1",
            "FIN–EUR low  33.4","FIN–EUR common\n31.9"],[TEAL,BLUE,WARM,GRAY],
            ["o","s","^","D"],["-","--","-.",":"],[0,0,5,-4]):
        zz = list(map(float,row[1:]))
        d.plot(nr,zz,c=col,marker=mk,ms=4,ls=ls)
        d.annotate(lab,(2500,zz[-1]),(2635,zz[-1]+dy),color=col,fontsize=7.4,va="center",
                   arrowprops={"arrowstyle":"-","color":col,"lw":1} if dy else None)
    d.set(xscale="log",xlim=(221,2730),xticks=nr,ylim=(0,51),yticks=[0,15,30,45],
          xlabel="Nominal reference draw size",ylabel="Mean raw out-of-bounds pairs (%)")
    d.annotate("47.7",(nr[0],float(scale[0][1])),(322,47.7),va="center",color=TEAL,fontsize=7.5,
               arrowprops={"arrowstyle":"-","color":TEAL,"lw":1})
    d.xaxis.set_major_formatter(ScalarFormatter())
    d.xaxis.set_minor_formatter(NullFormatter())
    d.tick_params(axis="x",which="minor",bottom=False)
    finish(fig,"Figure_2_Uncertainty_and_compatibility")

def proteomics():
    fig = figure(145)
    a = area(fig,.136,.600,.486,.322,"Retention and observed discordance","a")
    b = area(fig,.665,.591,.294,.332,"Availability across 550 pairs","b",True)
    c = area(fig,.177,.105,.445,.310,"Nine observed reversals, all unresolved","c")
    d = area(fig,.785,.125,.170,.290,"Release coverage","d")
    risk = si_rows("S5a.")
    names = ["All marginal","Absolute Z, top 60%","Absolute Z, matched","Z ratio, matched",
             "Point only","Box α=.001","Box α=.05","Box α=.50"]
    risk_out = []
    a.axvline(876,color=GRAY,lw=1,ls=":")
    X = []
    for i,(row,name) in enumerate(zip(risk,names)):
        den = int(row[1].replace(",",""))
        n = int(row[3].split("/")[0])
        yy = 100*n/den
        col = WARM if i<4 else (BLUE if i==4 else TEAL)
        mark = ["s","^","^","D","s","o","o","o"][i]
        point(a,den,yy,col,mark,i==4,24)
        l=h=None
        if n:
            l,h = map(float,re.findall(r"\d+\.\d+",row[4])[-2:])
            a.errorbar(den,yy,yerr=[[yy-l],[h-yy]],fmt="none",ecolor=col,lw=1,capsize=2)
        X.append((den,yy))
        risk_out.append((name,den,n,yy,l,h))
    assert [r[1:3] for r in risk_out]==[(1100,9),(660,5),(876,5),(876,1),(1018,0),(792,0),(876,0),(947,0)]
    export("fig3_operating_points","rule retained discordant observed_pct cluster_ci_lo cluster_ci_hi",risk_out)
    a.set(xlim=(627,1134),ylim=(-.14,1.59),yticks=[0,.5,1,1.5],xticks=[660,792,876,1018,1100],
          xticklabels=["660","792","876","1,018","1,100"],xlabel="Directions retained (of 1,100)",
          ylabel="Observed discordance among retained (%)")
    for i,xy,txt,col in [
        (0,(1073,1.30),"All marginal\n9/1,100",WARM),(1,(678,1.2),"Top 60% |Z|\n5/660",WARM),
        (2,(891,.82),"|Z|  5/876",WARM),(3,(897,.34),"Z ratio  1/876",WARM),
        (4,(1020,.18),"Point only\n0/1,018",BLUE),(5,(737,.24),"α=.001",TEAL),
        (6,(785,.46),"Box α=.05\n0/876",TEAL),(7,(967,.16),"α=.50",TEAL),
    ]:
        note(a,X[i],xy,txt,col,ha="right" if i==0 else "left")
    published = [(149,"Missing or\nmonomorphic",GRAY),(263,"In raw\nbounds",TEAL),(138,"Raw\nexceedance",WARM)]
    assert sum(n for n,_,_ in published)==550 and sum(n for n,_,_ in published[1:])==401
    export("fig3_pair_status","status count denominator",[("missing_or_monomorphic",149,550),
           ("computable",401,550),("in_raw_bounds",263,401),("raw_exceedance",138,401),
           ("raw_exceedance_pass_gcta20",133,138)])
    for i,(nn,co) in enumerate([(149,GRAY),(401,BLUE)]):
        xx = 0 if i==0 else 149/550
        b.add_patch(Rectangle((xx,.76),nn/550,.13,facecolor=co,edgecolor="white",lw=1))
        label(b,xx+nn/1100,.825,str(nn),color="white",ha="center",va="center")
    label(b,0,.69,"Missing /\nmonomorphic",va="top",fontsize=7.5)
    missing = next(r for r in tsv("Direction_retention_by_reference.tsv")
                   if r["reference_state"] == "missing_or_monomorphic")
    assert (int(missing["eligible_directions"]),int(missing["retained"]),
            int(missing["retained_discordances"])) == (298,267,0)
    label(b,0,.46,f'{missing["retained"]}/{missing["eligible_directions"]}\nretained',
          va="top",color=BLUE,fontsize=7.5)
    label(b,.65,.69,"Computable",ha="center",va="top",fontsize=7.5)
    b.annotate("",(.65,.48),(.65,.61),arrowprops={"arrowstyle":"->","lw":1,"color":BLUE})
    left = 149/550
    for nn,name,col in published[1:]:
        b.add_patch(Rectangle((left,.34),nn/550,.13,facecolor=col,edgecolor="white",lw=1))
        label(b,left+nn/1100,.405,str(nn),ha="center",va="center",color="white")
        label(b,left+nn/1100,.29,name,ha="center",va="top",fontsize=7.5,color=col)
        left+=nn/550
    label(b,1,.057,"133 of 138 pass the GCTA 0.20 filter",ha="right",fontsize=7.5,color=WARM)

    rev = si_rows("Supplementary Table S16.")
    assert len(rev)==9 and all(r[-1]=="Unresolved" for r in rev)
    rev = sorted(rev,key=lambda r: (float(r[6].strip("$"))>0,-abs(float(r[6].strip("$"))-float(r[7].strip("$")))))
    export("fig3_reversals","release assay gene variant position_partner marginal conditional status",
           [(*r[1:3],r[3].strip("*"),*r[4:6],r[6].strip("$"),r[7].strip("$"),r[8]) for r in rev])
    zero(c)
    release_names = {"deCODE SomaScan":"deCODE","UKB_Olink_EUR":"Eldjarn","UKB_WGS_EUR":"Hawkes"}
    for i,row in enumerate(rev):
        x0,x1 = [float(v.strip("$")) for v in row[6:8]]
        assert x0*x1<0
        c.plot([x0,x1],[i]*2,color=GRAY,lw=1)
        point(c,x0,i,BLUE,"o",True,20)
        point(c,x1,i,WARM,"D",False,20)
    c.set(ylim=(8.55,-.54),yticks=range(9),yticklabels=[f"{r[3].strip('*')}  ·  {release_names[r[1]]}" for r in rev],
          xlim=(-.47,.50),xlabel="Reported association coefficient")
    c.legend(handles=[key(BLUE,"o","Marginal",True),key(WARM,"D","Published conditional")],
             loc="upper left",bbox_to_anchor=(-.07,-.18),ncol=2,handletextpad=.15,columnspacing=.75)
    rel = [r for r in tsv("Directional_audit.tsv") if r["kind"]=="release"]
    assert sum(int(r["retained"]) for r in rel)==876 and sum(int(r["denominator"]) for r in rel)==1100
    for i,r in enumerate(rel):
        n,k = int(r["retained"]),int(r["denominator"])
        f = 100*n/k
        d.plot([0,f],[i,i],color=PALE,lw=1.3)
        point(d,f,i,TEAL)
        d.text(f+5,i,f"{n}/{k}",va="center",fontsize=7.5)
    d.set(ylim=(3.62,-.55),yticks=range(4),yticklabels=["deCODE","Eldjarn EUR","Hawkes EUR","Hawkes AFR"],
          xlim=(0,126),xticks=[0,50,100],xlabel="Retained (%)")
    label(d,-.71,-.28,"UKB EUR overlap: 43 genes, 21 coordinate pairs",fontsize=7.4)
    finish(fig,"Figure_3_Proteomic_direction_audit")

def rare():
    fig = figure(126)
    a = area(fig,.047,.716,.91,.193,"A 190.4 kb locus and five reference carriers","a",True)
    b = area(fig,.088,.175,.245,.40,"C6 assay","b")
    c = area(fig,.395,.175,.247,.40,"C7 assay","c")
    d = area(fig,.728,.175,.235,.40,"C7 cross-protein sensitivity","d")
    g = (41_149_933,"C6","rs76202909",.00133)
    aa = (40_959_520,"C7","rs121964920",.00270)
    assert g[0]-aa[0]==190413
    export("fig4_variant_context","chr GRCh38 gene variant allele discovery_EAF",
           [(5,g[0],*g[1:3],"G",g[3]),(5,aa[0],*aa[1:3],"A",aa[3])])
    for x,v,allele in [(.020,aa,"A"),(.386,g,"G")]:
        label(a,x,.99,f"{v[1]}  {v[2]}",weight="bold",va="top",ha="left" if x<.1 else "right")
        label(a,x,.67,f"{v[0]:,}",va="top",ha="left" if x<.1 else "right")
        label(a,x,.125,f"{allele} EAF {v[3]:.5f}",va="top",ha="left" if x<.1 else "right")
    a.plot([.020,.386],[.37,.37],color=GRAY,lw=1)
    point(a,[.020,.386],[.37,.37],TEAL,"s",False,18)
    label(a,.203,.495,"190,413 bp",ha="center",fontsize=7.6)
    label(a,.203,.012,"chr5 · GRCh38",ha="center",fontsize=7.5)
    assert 3+2+498==503
    label(a,.46,.98,"Reference dosages  ·  503 records",weight="bold",va="top")
    for j in range(5):
        x0=.46+j*.048
        a.add_patch(Rectangle((x0,.43),.037,.23,color=WARM,lw=0))
        a.add_patch(Rectangle((x0,.18),.037,.23,facecolor=TEAL if j<3 else "white",edgecolor=TEAL,lw=1))
        label(a,x0+.0185,.545,"G",ha="center",va="center",color="white",fontsize=7.5)
        label(a,x0+.0185,.295,"A" if j<3 else "–",ha="center",va="center",
              color="white" if j<3 else TEAL,fontsize=7.5)
    label(a,.46,.008,"3 double  ·  2 G-only  ·  498 (0,0)",fontsize=7.5)
    label(a,.762,.66,"Omit one from 503:",va="top",fontsize=7.6)
    label(a,.762,.41,"Double → 2 double + 2 G-only",va="top",fontsize=7.4)
    label(a,.762,.19,"G-only → 3 double + 1 G-only",va="top",fontsize=7.4)
    export("fig4_carriers","scenario N double G_only neither",
           [("full_EUR",503,3,2,498),("omit_double",502,2,2,498),("omit_G_only",502,3,1,498)])
    inputs = tsv("Rare_C6_C7_marginals.tsv")
    cases = tsv("Rare_C6_C7_carrier_sensitivity.tsv")
    lo,hi,s = bounds(g[3],aa[3])
    assert np.isclose(hi,float(cases[0]["r"])) and np.isclose(s,1.4238294424)
    z = NormalDist().inv_cdf(1-.05/8)
    r = np.linspace(lo,hi,500)
    ext = np.linspace(hi,.78,84)
    envelope = []
    for i,(ax,row) in enumerate(zip([b,c],inputs)):
        mu = np.array([float(row[k]) for k in ("b_G","b_A")])
        se = np.array([float(row[k]) for k in ("se_G","se_A")])
        fit,L,H = coefficient_curves(r,s,mu,se,4)
        sensitivity = coefficient_curves(ext,s,mu,se,4)[0]
        assert H[i].max()<0 and H[1-i].max()>0
        envelope.extend((row["protein"],u,*v) for u,v in zip(r,zip(fit[0],L[0],H[0],fit[1],L[1],H[1])))
        ax.axvspan(hi,.795,color=TINT,lw=0)
        ax.axvline(hi,color=INK,lw=1)
        ax.axvline(float(cases[1]["r"]),color=WARM,ls=":",lw=1)
        zero(ax,"y")
        for j,col in [(i,TEAL),(1-i,WARM)]:
            ax.fill_between(r,L[j],H[j],color=col,alpha=.17,lw=0)
            ax.plot(r,fit[j],c=col,ls="-" if j==i else "-.")
            ax.plot(ext,sensitivity[j],c=col,ls="--",lw=1.1)
        v = mu + z*se
        w = mu - z*se
        touch = v[1]*s/w[0] if i==0 else v[0]/(s*w[1])
        assert abs(touch-[.4066,.5506][i])<.00012
        point(ax,touch,0,WARM,"o",True,22)
        note(ax,(touch,0),(.05 if i==0 else .08,1.39 if i==0 else 1.24),
             f"Envelope contact {touch:.3f}",WARM)
        if i==0:
            cross=mu[1]*s/mu[0]
            assert abs(cross-.5616)<.00015
            point(ax,cross,0,WARM,"D",False,18)
            note(ax,(cross,0),(.21,-4.50),f"Point crosses {cross:.3f}",WARM)
        ax.set(xlim=(lo,.795),ylim=(-5.05,1.87),xticks=[0,.2,.4,.6,.773],
               xticklabels=["0",".2",".4",".6",".773"],yticks=[-4,-2,0],xlabel="Signed LD correlation")
    b.set_ylabel("Conditional coefficient")
    export("fig4_assay_envelope","assay r G_point G_lo G_hi A_point A_lo A_hi",envelope)
    rr=np.linspace(.65,.88,401)
    d.axvspan(hi,.884,color=TINT,lw=0)
    d.axvline(hi,color=INK,lw=1)
    zero(d,"y")
    d.plot(rr,coefficient_curves(rr,s,mu,se,4)[0][0],color=WARM)
    for j,(row,kind,xytext) in enumerate(zip(cases,["Bound","Full EUR","Omit double","Omit G-only"],
                      [(.652,.46),(.759,1.11),(.708,-.42),(.837,1.72)])):
        rx,vy=map(float,[row["r"],row["theta_G_C7"]])
        vfit = coefficient_curves(np.array([rx]),s,mu,se,4)[0][0,0]
        assert abs(vfit-vy)<1.1e-5
        col=[INK,WARM,BLUE,WARM][j]
        point(d,rx,vy,col,["s","o","v","^"][j],j==2,26)
        note(d,(rx,vy),xytext,f"{kind}\n{vy:+.3f}".replace("\n-", "\n−"),col,
             ha="right" if j==3 else "left")
    d.set(xlim=(.648,.884),ylim=(-.76,2.0),xticks=[.65,.70,.80,.87],yticks=[-.5,0,.5,1,1.5,2],
          xlabel="Signed LD correlation",ylabel="C7 coefficient, G allele")
    fig.legend(handles=[Line2D([],[],color=TEAL,label="Same-gene direction"),
                        Line2D([],[],color=WARM,ls="-.",label="Cross-protein direction"),
                        Line2D([],[],color=WARM,ls="--",label="External sensitivity outside the working interval")],
               loc="lower left",bbox_to_anchor=(.06,.012),ncol=3,columnspacing=1.25)
    finish(fig,"Figure_4_Complement_carrier_sensitivity")

def application():
    fig = figure(150)
    a = area(fig,.125,.587,.278,.339,"One MDD candidate report","a")
    am = area(fig,.424,.587,.094,.339,blank=True)
    b = area(fig,.634,.587,.325,.339,"Twenty rRSS windows","b")
    c = area(fig,.043,.333,.918,.131,"Which OneK1K matrix is the comparison?","c",True)
    d = area(fig,.183,.111,.297,.147,"Matched to the 26 proxy sets","d")
    e = area(fig,.590,.111,.290,.147,"Reference-unmatched sets","e")
    focal = "MDD_chr10_rs1021363"
    all_matches = tsv("U3_CS_matching.tsv")
    m, = [r for r in all_matches if r["locus"]==focal and r["left"]=="robust" and r["right"]=="robust_projection"]
    old,new = [set(m[key].split(";")) for key in ("members_left","members_right")]
    pips = {r["marker"]:r for r in tsv("MDD_rs1021363_rRSS_PIP.tsv")}
    assert len(pips)==200 and len(old)==7 and len(new)==10 and old<new and float(m["Jaccard"])==.7
    assert m["lead_left"].startswith("rs2496014|") and m["lead_right"]==m["marginal_lead"] in old
    ordered = sorted(new,key=lambda k:(-max(float(pips[k][key]) for key in ("PIP_left","PIP_right")),k))
    export("fig7_mdd_union","variant_GRCh38 PIP_raw PIP_projected in_raw in_projected marginal_lead raw_lead projected_lead",
           [(k,pips[k]["PIP_left"],pips[k]["PIP_right"],k in old,k in new,k==m["marginal_lead"],
             k==m["lead_left"],k==m["lead_right"]) for k in ordered])
    for i,k in enumerate(ordered):
        xx,yy = map(float,(pips[k]["PIP_left"],pips[k]["PIP_right"]))
        a.plot([xx,yy],[i,i],color=GRAY,lw=1)
        point(a,xx,i,BLUE,"o",True,20)
        point(a,yy,i,TEAL,"s",False,16)
        for xi,inset,col in [(.30,k in old,BLUE),(.80,k in new,TEAL)]:
            point(am,xi,i,col,"s",not inset,19)
        for lead,value,col,offset in [(m["lead_left"],xx,BLUE,-.15),(m["lead_right"],yy,TEAL,.15)]:
            if k==lead:
                a.text(value+.015,i+offset,"1",color=col,va="center",fontsize=7.8,weight="bold")
    a.set(xlim=(-.012,.31),ylim=(9.55,-.65),yticks=range(10),
          yticklabels=[k.split("|")[0] for k in ordered],xticks=[0,.1,.2,.3],
          xlabel="Posterior inclusion probability")
    am.set(ylim=(9.55,-.65))
    label(am,.53,1.091,"Set membership",ha="center",fontsize=7.5)
    label(am,.30,1.017,"Raw",ha="center",fontsize=7.5,color=BLUE)
    label(am,.80,1.017,"Proj.",ha="center",fontsize=7.5,color=TEAL)
    label(a,-.37,-.225,"7 → 10 members  ·  Label 1 shows top rank within the set",fontsize=7.5)

    diag_all = [r for r in tsv("U3_locus_comparisons.tsv") if r["cohort"]=="MDD"]
    standard = [r for r in diag_all if (r["left"],r["right"])==("raw","projection")]
    diag = [r for r in diag_all if (r["left"],r["right"])==("robust","robust_projection")]
    assert len(diag)==len(standard)==20
    for comparison,ncounts in [(diag,[23,22]),(standard,[25,25])]:
        assert [sum(int(r[k]) for r in comparison) for k in ["n_left","n_right"]]==ncounts
        assert sum(r["changed_or_unmatched"]=="True" for r in comparison)==7
    assert all(r["fallback_left"]==r["fallback_right"]=="False" for r in diag)
    x = [float(r["s_right"])-float(r["s_left"]) for r in diag]
    y = [float(r["max_abs_PIP"]) for r in diag]
    change = []
    for r in diag:
        rows = [v for v in all_matches if v["locus"]==r["locus"] and v["left"]=="robust" and v["right"]=="robust_projection"]
        changed = any(v["status"]!="exact" or v["lead_left"]!=v["lead_right"] for v in rows)
        assert changed==(r["changed_or_unmatched"]=="True")
        change.append(changed)
    imax = int(np.argmax(y))
    ix = next(i for i,r in enumerate(diag) if r["locus"]==focal)
    assert not change[imax] and abs(y[imax]-.51363)<1e-5 and change[ix]
    export("fig7_mdd_windows","locus mismatch_raw mismatch_projected delta_mismatch max_abs_delta_PIP changed max_delta_variant_GRCh38",
           [(r["locus"],r["s_left"],r["s_right"],dv,dp,ch,r["max_diff_marker"]) for r,dv,dp,ch in zip(diag,x,y,change)])
    inset = b.inset_axes([.45,.29,.53,.37],facecolor="white")
    xlim = (min(x)-.003,max(x)+.003)
    b.vlines(0,-.021,.43,color=GRAY,linestyle=':',linewidth=1)
    inset.vlines(0,0,.058,color=GRAY,linestyle=':',linewidth=1)
    for ax in [b,inset]:
        for xx,yy,ch in zip(x,y,change):
            if ax==b or yy<=.09:
                point(ax,xx,yy,WARM if ch else BLUE,"D" if ch else "o",not ch,17)
        ax.set_xlim(xlim)
    inset.set(ylim=(0,.09),yticks=[.00,.09],xticks=[])
    label(inset,.04,1.035,"Detail: 0–0.09",va="bottom",fontsize=7.5,
          bbox={"fc":"white","ec":"none","pad":.45})
    inset.tick_params(labelsize=7,length=2)
    inset.title.set_fontsize(7.3)
    b.set(ylim=(-.021,.55),yticks=[0,.15,.30,.45],xlabel="Change in null-model mismatch estimate",ylabel="Largest absolute PIP change")
    note(b,(x[imax],y[imax]),(x[imax]+.0047,.487),"rs1931388 window\nrs55993507: 0.514",BLUE,
         bbox={"fc":"white","ec":"none","pad":.65})
    inset.annotate("rs1021363",(x[ix],y[ix]),(.05,.77),textcoords="axes fraction",
                   ha="left",va="top",fontsize=7.4,color=WARM,
                   bbox={"fc":"white","ec":"none","pad":.55},arrowprops={"arrowstyle":"-","color":WARM,"lw":1})
    b.legend(handles=[key(WARM,"D","Set or lead changed"),key(BLUE,"o","Set and lead preserved",True)],
             loc="upper left",bbox_to_anchor=(-.03,-.23),ncol=2,columnspacing=.65,handletextpad=.20,fontsize=7.5)

    tracks = [
        ("1,104 array sample records","Dosage Pearson matrix", "26 comparison sets"),
        ("981 linked RNA donor labels","981-donor genotype proxy", "EUR projection closer in 10/10 genes"),
        ("982 inferred observations","Spearman, adjusted expression", "Effective covariance unavailable"),
    ]
    export("fig7_onek1k_identity","input model role",tracks)
    for i,(left,middle,right) in enumerate(tracks):
        yy = .80-i*.31
        c.plot([0,1],[yy-.14]*2,color=PALE,lw=1)
        label(c,0,yy,left,va="center",weight="bold",fontsize=7.8)
        label(c,.33,yy,"→",va="center",color=GRAY)
        label(c,.385,yy,middle,va="center",fontsize=7.8)
        label(c,.64,yy,"→",va="center",color=GRAY)
        label(c,.69,yy,right,va="center",fontsize=7.8,color=TEAL if i==1 else INK)

    one = si_rows("Supplementary Table S10.")
    assert [r[0] for r in one]==["EUR (503)","FIN (99)","AFR (660)"]
    observed = []
    for i,row in enumerate(one):
        for j,engine in enumerate(["Standard","rRSS"]):
            yy = i*2.35+j
            col = [BLUE,TEAL][j]
            mk = ["s","o"][j]
            for q,ax in enumerate([d,e]):
                u,v = map(int,row[1+(2*j)+q].split("/"))
                ax.plot([u,v],[yy]*2,color=col,lw=1)
                point(ax,u,yy,col,mk,True,26)
                point(ax,v,yy,col,mk,False,9 if u==v else 17)
                label_x = max(u,v)+(0.55 if q==0 else 2)
                ax.text(label_x,yy,f"{u}→{v}",va="center",fontsize=7.5,color=col)
            observed.append((row[0],engine,*[v.strip() for field in row[1+2*j:3+2*j] for v in field.split("/")],
                             *([v.strip() for v in row[5].split("/")] if j else ("NA","NA"))))
        label(e,1.05,(6.12-(i*2.35+1))/(6.12+.53),row[5].replace(" / ","→"),va="center",ha="center",fontsize=7.5)
    export("fig7_onek1k_sets","panel engine matched_raw matched_projected unmatched_raw unmatched_projected fallback_raw fallback_projected",observed)
    for ax in [d,e]:
        ax.set(ylim=(6.12,-.53),xlabel="Credible sets (count)")
    d.set(yticks=[0,1,2.35,3.35,4.7,5.7],
          yticklabels=["EUR 503  ·  Std","rRSS","FIN 99  ·  Std","rRSS","AFR 660  ·  Std","rRSS"],xlim=(15,29.7),xticks=[16,20,24,28])
    e.set(yticks=[],xlim=(-2,60),xticks=[0,15,30,45])
    label(e,1.05,1.02,"rRSS\nfallback",ha="center",fontsize=7.5)
    fig.legend(handles=[key(INK,"o","Raw input",True),key(INK,"o","Projected input")],
               loc="lower left",bbox_to_anchor=(.64,.003),ncol=2,handletextpad=.15,columnspacing=.8)
    finish(fig,"Figure_7_Candidate_and_reference_audit")

def source_manifest():
    si = SI.relative_to(ROOT).as_posix()
    groups = [
        (1,"a–d","deterministic construction",["$script",si]),
        (2,"a","frozen directional counts",["Direction_simulation_exact_counts.tsv",si]),
        (2,"b,c","reported aggregate and archived window flags",[si,"QC_simulation_by_window.tsv","Reference_size_archive.tsv"]),
        (3,"a–d","reported aggregate",[si,"Directional_audit.tsv","Direction_retention_by_reference.tsv","Empirical_reversals_archived.tsv"]),
        (4,"a–d","reported aggregate and deterministic recomputation",
         [si,"Rare_C6_C7_marginals.tsv","Rare_C6_C7_carrier_sensitivity.tsv"]),
        (5,"a,c","reported aggregate",[si]),
        (5,"b","frozen window pairs",["Chr22_finite_target_distances.tsv"]),
        (5,"d,e","five derived paths and seven scores",
         ["Holdout_ranked_paths_available_arms.tsv","Holdout_candidate_resolution_available_arms.tsv",
          "Holdout_paired_intervals_verified.tsv","U0_holdout_139.tsv","Holdout_matched_candidates_all_arms.tsv",
          "Holdout_ranked_paths_all_arms.tsv","Holdout_scored_fit_records.json",si]),
        (6,"a,b","deterministic construction",["$script",si]),
        (6,"c,d","paired summaries",["paired_official.tsv","matched_recall.tsv","policy_paths.tsv"]),
        (7,"a,b","frozen variant and window records",
         ["MDD_rs1021363_rRSS_PIP.tsv","U3_CS_matching.tsv","U3_locus_comparisons.tsv"]),
        (7,"c–e","reported aggregate",[si,"onek1k_eqtl_audit.json","onek1k_crosswalk_checks.json",
                                    "onek1k_candidate_reference_sensitivity.json"]),
    ]
    rows = []
    for number,panels,status,names in groups:
        for n in names:
            path = Path(__file__) if n=="$script" else SI if n==si else SOURCE/n
            rows.append((number,panels,status,path.relative_to(ROOT).as_posix(),
                         hashlib.sha256(path.read_bytes()).hexdigest()))
    export("source_manifest","figure panels status path SHA256",rows)

if __name__ == "__main__":
    for i,draw in [(1,geometry),(6,propagation),(5,benchmark),(2,controls),(3,proteomics),(4,rare),(7,application)]:
        if not sys.argv[1:] or str(i) in sys.argv[1:]:
            draw()
    source_manifest()
