import sys, json
sys.path.insert(0,'gqc/repo/src')
from pyscf import scf, __config__
__config__.dft_rks_RKS_small_rho_cutoff = 0.0
__config__.dft_rks_RKS_prune = None
orig = scf.hf.SCF.density_fit
mode = sys.argv[1]            # exact | df
if mode == 'exact':
    scf.hf.SCF.density_fit = lambda self, *a, **k: self
import gqc_rxn.pyscf_plugin as pp
from gqc_rxn.pyscf_plugin import evaluate_gqc_rxn3c
_orig_build = pp.build_pyscf_rxn3c_calculator
NR, NA = int(__import__('os').environ.get('NR','99')), int(__import__('os').environ.get('NA','590'))
def _patched(mol, cand, **kw):
    mf = _orig_build(mol, cand, **kw)
    mf.small_rho_cutoff = 0.0
    mf.grids.atom_grid = (NR, NA)
    mf.grids.prune = None
    return mf
pp.build_pyscf_rxn3c_calculator = _patched
mols = {
 'ch3cl': (['C','Cl','H','H','H'], [[0,0,0],[0,0,1.78],[1.0287,0,-0.3630],[-0.5143,0.8908,-0.3630],[-0.5143,-0.8908,-0.3630]], 0, 0),
 'nh4': (['N','H','H','H','H'], [[0,0,0],[0.5946,0.5946,0.5946],[-0.5946,-0.5946,0.5946],[-0.5946,0.5946,-0.5946],[0.5946,-0.5946,-0.5946]], 1, 0),
 'hi': (['H','I'], [[0,0,0],[0,0,1.609]], 0, 0),
 'h2o': (['O','H','H'], [[0,0,0.1173],[0,0.7572,-0.4692],[0,-0.7572,-0.4692]], 0, 0),
}
name = sys.argv[2]; grid = int(sys.argv[3])
sym, xyz, q, s = mols[name]
r = evaluate_gqc_rxn3c(sym, xyz, charge=q, spin=s, grid_level=grid, compute_forces=(len(sys.argv)>4), conv_tol=1e-11)
print(mode, name, 'grid', grid, 'E=%.10f elec=%.10f d4=%.10f srb=%.10f conv=%s' % (r.energy_eh, r.e_elec_eh, r.e_d4_eh, r.e_srb_eh, r.converged))
if r.forces_eh_bohr is not None: print(r.forces_eh_bohr)
