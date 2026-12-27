from array import array
import ROOT as R

source = R.TFile.Open("HPGe_Co60_100MHz_4000.root")
tree = source.Get("events")
N, M = int(tree.GetEntries()), 2500
tree.GetEntry(0)
ts = [tree.ts0, tree.ts1]
wave = [list(tree.wave0), list(tree.wave1)]
print(N, "pairs    ts1 - ts0 =", ts[1]-ts[0], "ns")

c = R.TCanvas("preamp", "", 1380, 440)
c.SetCanvasSize(1380, 440)
c.SetMargin(.09, .025, .16, .055)
c.SetTicks(1, 1)
axes = c.DrawFrame(-5.05, -650, 20.05, 65)
axes.SetXTitle("Time (#mus)")
axes.SetYTitle("Preamp voltage (mV)")
for axis in (axes.GetXaxis(), axes.GetYaxis()):
    axis.SetLabelSize(.044)
    axis.SetTitleSize(.047)
axes.GetYaxis().SetTitleOffset(.78)
curves = []
legend = R.TLegend(.74,.60,.93,.83)
for j, color in enumerate(("#1557A1", "#C45010")):
    t = array("d", ((ts[j]-ts[0]+10*(n-500))/1000 for n in range(M)))
    g = R.TGraph(M, t, array("d", wave[j]))
    legend.AddEntry(g, f"HPGe {j}", "l")
    g.SetLineColor(R.TColor.GetColor(color))
    g.SetLineWidth(2)
    g.Draw("L")
    curves.append(g)
legend.SetBorderSize(0)
legend.SetFillStyle(0)
legend.Draw()
c.Draw()

from types import SimpleNamespace

pulses = []
for e in tree:
    v = []
    for raw in (e.wave0, e.wave1):
        w = list(raw)
        baseline = sum(w[:400])/400
        v.append(array("d", (baseline-u for u in w)))
    pulses.append(SimpleNamespace(ts=(e.ts0, e.ts1), v=v))

def fast(v, L=10, G=10):
    h = 2*L+G
    u = [0.]*h + list(v)
    F = []
    S = 0.
    for i in range(h, len(u)):
        S += u[i]-u[i-L]-u[i-L-G]+u[i-h]
        F.append(S/L)
    return F
