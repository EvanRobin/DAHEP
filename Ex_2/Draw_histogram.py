import uproot
import numpy as np
import matplotlib.pyplot as plt
import awkward as ak

def CalculateMass(particle):
    return np.sqrt(pow(particle["E"],2)-pow(particle["px"],2)-pow(particle["py"],2)-pow(particle["pz"],2))

file = uproot.open("/home/evanrobinbrooks/cms-analysis/data/ggH125/ZZ4lAnalysis.root")
tree = file["ZZTree"]["candTree"]

Leptons= tree.arrays(["LepPt","LepEta","LepPhi"])

LeptonsCart= {
            "px":Leptons["LepPt"]*np.cos(Leptons["LepPhi"]),
            "py":Leptons["LepPt"]*np.sin(Leptons["LepPhi"]),
            "pz":Leptons["LepPt"]*np.sinh(Leptons["LepEta"])
            }

E = np.sqrt(sum([pow(value,2) for value in LeptonsCart.values()])) #E=px^2+py^2+pz^2 make an array ig



LeptonsCart4Vector = {**LeptonsCart, "E": E}

Z1,H={},{}
for key in LeptonsCart4Vector.keys(): #need to convert to akk array to apply arithmetic operations
    Z1[str(key)]=ak.Array([sum(i[:2]) for i in LeptonsCart4Vector[str(key)]]) #Z1=l1+l2
    H[str(key)]=ak.Array([sum(i[:4]) for i in LeptonsCart4Vector[str(key)]]) #H=l1+l2+l3+l4

Z1_InvMass, H_InvMass = CalculateMass(Z1), CalculateMass(H)

plt.figure(figsize=(8, 6))
plt.hist(Z1_InvMass, bins=100, range=(50,150), color='blue', alpha=0.7,label="Z1")
plt.hist(H_InvMass, bins=100, range=(50,150), color='red', alpha=0.7, label="H")
plt.xlabel("$m_{4l}$/GeV")
plt.ylabel("Events")
plt.title("ggH125")
plt.legend()
plt.savefig('/home/evanrobinbrooks/cms-analysis/Ex_2/ggH125_InvMass.png')