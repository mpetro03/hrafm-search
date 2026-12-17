"""lewis - chemistry check: neutral closed-shell structure of a ring skeleton with groups, as SMILES"""
import numpy as np, networkx as nx
from rdkit import Chem
def lewis(m):
    """closed-shell neutral Lewis structure from the skeleton: kekulise with fixed element valences. returns smiles or None"""
    d=m.deg(); n=len(m.V); el=['C']*n; need=np.zeros(n,int); rw=Chem.RWMol()
    for i in range(n):
        g=m.G.get(i); el[i]={'N':'N','NH':'N','Nq':'N','O':'O','S':'S'}.get(g,'C'); rw.AddAtom(Chem.Atom(el[i]))
    for a,b in sorted(m.B): rw.AddBond(int(a),int(b),Chem.BondType.SINGLE)
    for i in range(n):      # one double bond needed at every sp2 atom that has no exocyclic one
        g=m.G.get(i); need[i]=1 if (el[i]=='C' and g not in('=O','CH2')) or g=='N' else 0
    Gr=nx.Graph(); Gr.add_nodes_from([i for i in range(n) if need[i]]); Gr.add_edges_from([(a,b) for a,b in m.B if need[a] and need[b]]); mt=nx.max_weight_matching(Gr,maxcardinality=True); 
    unpaired=int(need.sum())-2*len(mt)
    for a,b in mt: rw.GetBondBetweenAtoms(int(a),int(b)).SetBondType(Chem.BondType.DOUBLE)
    def add(i,e,bt=Chem.BondType.SINGLE): k=rw.AddAtom(Chem.Atom(e)); rw.AddBond(int(i),k,bt); return k
    for i,g in m.G.items():
        if g=='=O': add(i,'O',Chem.BondType.DOUBLE)
        if g=='OH': add(i,'O')
        if g=='NH2': add(i,'N')
        if g=='CH3': add(i,'C')
        if g=='Cl': add(i,'Cl')
        if g=='Br': add(i,'Br')
        if g=='COOH': k=add(i,'C'); add(k,'O',Chem.BondType.DOUBLE); add(k,'O')
    if unpaired: return None,unpaired
    q=rw.GetMol(); Chem.SanitizeMol(q); return Chem.MolToSmiles(q),0
