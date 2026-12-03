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

E = np.sqrt(sum([pow(value,2) for value in LeptonsCart.values()]))

LeptonsCart4Vector = {**LeptonsCart, "E": E}

Z2={}
for key in LeptonsCart4Vector.keys(): #need to convert to akk array to apply arithmetic operations
    Z2[str(key)]=ak.Array([sum(i[2:4]) for i in LeptonsCart4Vector[str(key)]]) 
        
    

Z2_InvMass = CalculateMass(Z2)
plt.figure(figsize=(8, 6))
plt.hist(Z2_InvMass, bins=100, range=(50,150), color='blue', alpha=0.7,label="Z2")
plt.xlabel("$m_{Z2}$/GeV")
plt.ylabel("Events")
plt.title("ggH125")
plt.legend()
plt.savefig('/home/evanrobinbrooks/cms-analysis/Ex_2/Z2_InvMass.png')