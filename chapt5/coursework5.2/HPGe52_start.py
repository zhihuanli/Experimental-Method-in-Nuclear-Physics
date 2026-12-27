import ROOT as R

source = R.TFile.Open("HPGe_Co60_100MHz_4000.root")
tree = source.Get("events")
print(tree.GetEntries(), "pairs")

c = R.TCanvas("preamp", "", 1100, 370)
c.Divide(2, 1)
c.cd(1)
tree.Draw("wave0:Iteration$", "", "L", 1)
c.cd(2)
tree.Draw("wave1:Iteration$", "", "L", 1)
c.Draw()

from array import array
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
