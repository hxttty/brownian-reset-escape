"""Draw the arbitrary-start boundary and the two-rate example as vector PDFs.

Run with Python 3.9+ and ReportLab. All coordinates are calculated from the
mean-time formula or its contact conditions. No input table is digitized.
"""

import math
from pathlib import Path

from reportlab.lib.colors import HexColor, white
from reportlab.pdfgen.canvas import Canvas

from make_figure import label, line
from verify import mean_ratio
from verify_general import U_T, both_wells, coexistence, threshold_contact, upper_root


OUT = Path(__file__).resolve().parent
INK = HexColor("#203844")
TEAL = HexColor("#08756e")
RUST = HexColor("#a45029")
LIGHT = HexColor("#cdd9d9")
MINT = HexColor("#e7f1ed")
PEACH = HexColor("#f6ddc7")
GRAY = HexColor("#edf0f1")
SIZE = (640, 255)


class Panel:
    def __init__(self, canvas, left, right, xlim, ylim, logx=False):
        self.canvas = canvas
        self.left, self.right = left, right
        self.bottom, self.top = 55, 209
        self.transform = math.log10 if logx else float
        self.x0, self.x1 = [self.transform(v) for v in xlim]
        self.y0, self.y1 = ylim

    def xy(self, x, y):
        return (self.left + (self.right-self.left)*(self.transform(x)-self.x0)/(self.x1-self.x0),
                self.bottom + (self.top-self.bottom)*(y-self.y0)/(self.y1-self.y0))

    def curve(self, points, color, width=1.8, fill=None, dashed=False):
        c = self.canvas
        c.saveState()
        frame = c.beginPath()
        frame.rect(self.left, self.bottom, self.right-self.left, self.top-self.bottom)
        c.clipPath(frame, stroke=0, fill=0)
        if dashed:
            c.setDash(3, 2)
        line(c, [self.xy(x, y) for x, y in points], color, width, closed=fill is not None, fill=fill)
        c.restoreState()

    def axes(self, xticks, yticks, xlabel, ylabel):
        c = self.canvas
        for value, text in xticks:
            x, _ = self.xy(value, self.y0)
            line(c, [(x,self.bottom),(x,self.top)], LIGHT, 0.45)
            label(c, x, self.bottom-13, text, 9.3, "center")
        for value, text in yticks:
            y = self.bottom+(self.top-self.bottom)*(value-self.y0)/(self.y1-self.y0)
            line(c, [(self.left,y),(self.right,y)], LIGHT, 0.45)
            label(c, self.left-5, y-3, text, 9.3, "right")
        line(c, [(self.left,self.top),(self.left,self.bottom),(self.right,self.bottom)], INK, 0.8)
        label(c, (self.left+self.right)/2, self.bottom-28, xlabel, 10, "center")
        c.saveState()
        c.translate(self.left-37, (self.bottom+self.top)/2)
        c.rotate(90)
        label(c, 0, 0, ylabel, 10, "center")
        c.restoreState()

    def dot(self, x, y, color, radius=2.7):
        self.canvas.setFillColor(color)
        self.canvas.circle(*self.xy(x,y), radius, fill=1, stroke=0)


def grid(start, stop, count):
    return [start+(stop-start)*i/(count-1) for i in range(count)]


def new_canvas(name, title):
    c = Canvas(str(OUT/name), pagesize=SIZE, invariant=1)
    c.setTitle(title)
    c.setFillColor(white)
    c.rect(0, 0, *SIZE, fill=1, stroke=0)
    return c


def boundary_figure():
    c = new_canvas("global-boundary.pdf", "Global boundary for cessation of resetting")
    dt, de = math.sqrt(U_T), 1/math.sqrt(5)
    # Resolve the two branches and their endpoints explicitly.
    ds = grid(0, dt, 81) + grid(dt, de, 141)[1:] + grid(de, 1, 80)[1:]
    qc = [(d, threshold_contact(d)[0] if d<de else 1.0) for d in ds]
    m = [(d,(1+d*d)/6) for d in ds]
    a = Panel(c, 51, 300, (0,1), (0,1))
    b = Panel(c, 379, 620, (.305,.453), (.96,1.001))
    a.curve([(0,0),(1,0)]+list(reversed(m)), GRAY, 0, GRAY)
    a.curve(m+list(reversed(qc)), MINT, 0, MINT)
    a.curve(qc+[(1,1),(0,1)], PEACH, 0, PEACH)
    a.axes([(i/5,f"{i/5:g}") for i in range(6)], [(i/5,f"{i/5:g}") for i in range(6)],
           "Start offset d", "Reset position q")
    a.curve(m, INK, 1.2)
    a.curve(qc, TEAL)
    a.dot(dt,upper_root(U_T),RUST)
    label(c,51,229,"A   Global classification",13,bold=True)
    label(c,379,229,"B   Upper boundary near the wall",13,bold=True)
    b.axes([(x,t) for x,t in ((.31,".31"),(.34,".34"),(.37,".37"),(.40,".40"),(.43,".43"),(.45,".45"))],
           [(v,f"{v:.2f}") for v in (.96,.97,.98,.99,1)],"Start offset d","Reset position q")
    b.curve(qc, TEAL, 2.0)
    b.curve([(d,upper_root(d*d)) for d in grid(dt,.39,70)], RUST, 1.4, dashed=True)
    b.dot(dt,upper_root(U_T),RUST)
    b.dot(de,1,TEAL)
    for x, y, text, dx, dy in [(dt,upper_root(U_T),"higher-order point",16,-17),
                                (de,1,"limiting wall",-52,-27)]:
        xx, yy = b.xy(x,y)
        line(c,[(xx,yy),(xx+dx/2,yy+dy/2)],INK,.6)
        label(c,xx+dx,yy+dy,text,8.5)
    for xx, color, name in [(51,GRAY,"No gain at zero wait"),(177,MINT,"Continuous stop"),(292,PEACH,"Finite-rate stop")]:
        c.setFillColor(color)
        c.setStrokeColor(LIGHT)
        c.rect(xx,6.5,10,7,fill=1,stroke=1)
        label(c,xx+14,6,name,8.7)
    line(c,[(412,10),(432,10)],TEAL,1.8)
    label(c,437,6,"Global boundary",8.7)
    c.setDash(3,2)
    line(c,[(522,10),(542,10)],RUST,1.4)
    c.setDash()
    label(c,547,6,"Local neutral line",8.7)
    c.save()


def switching_figure():
    c = new_canvas("rate-switch.pdf", "Equal mean escape times at two positive resetting rates")
    d, b = .6, .9999
    a_tie, wells = coexistence(d,b,.237,.238)
    s1, s2 = [z*z for z,_ in wells]
    mean = wells[0][1]
    a = Panel(c, 56, 302, (9, 12000), (-2.2,15.2), logx=True)
    p = Panel(c, 382, 618, (.237,.238), (-.32,.45))
    label(c,56,229,"A   Two equal minima",13,bold=True)
    label(c,382,229,"B   Which rate wins?",13,bold=True)
    a.axes([(v,t) for v,t in [(10,"10"),(100,"100"),(1000,"1000"),(10000,"10000")]],
           [(v,str(v)) for v in (0,5,10,15)],"Reset rate s (log scale)","1000 (R - Rslow)")
    a.curve([(9,0),(12000,0)],INK,.85,dashed=True)
    rates = sorted([math.exp(x) for x in grid(math.log(9),math.log(12000),420)] + [s1,s2])
    a.curve([(s,1000*(mean_ratio(d,b,s,a_tie)-mean)) for s in rates],TEAL)
    for s, title in [(s1,"15.70"),(s2,"1918.79")]:
        a.dot(s,0,RUST)
        x,y = a.xy(s,0)
        label(c,x,y-13,title,9.5,"center",True,RUST)
    p.axes([(.237,".2370"),(.23725,".23725"),(.2375,".2375"),(.23775,".23775"),(.238,".2380")],
           [(v,f"{v:.1f}") for v in (-.2,0,.2,.4)],
           "Mean wait a","1000 (Rfast - Rslow)")
    p.curve([(.237,0),(.238,0)],INK,.85,dashed=True)
    def gap(cost):
        slow, fast = both_wells(d,b,cost)
        return 1000*(fast[1]-slow[1])
    costs = grid(.237,.238,61)
    p.curve([(cost,gap(cost)) for cost in costs],TEAL)
    p.dot(a_tie,0,RUST)
    t, y = p.xy(a_tie,0)
    label(c,t+6,y-13,"coexistence",9.3,color=RUST)
    label(c,p.left+7,p.top-19,"Slow rate wins above zero",9.3,color=INK)
    label(c,p.right-3,p.bottom+9,"Fast rate wins below zero",9.3,"right",color=INK)
    label(c,56,6,"At coexistence both means equal 0.74678821146 times the no-reset mean.   Start d = 0.6, reset b = 0.9999.",9.3)
    c.save()


if __name__ == "__main__":
    boundary_figure()
    switching_figure()
