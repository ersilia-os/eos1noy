import sys
import time
import requests
from standardiser import standardise
from rdkit import Chem
import urllib
from rdkit import Chem
from rdkit import DataStructs
from rdkit.Chem import AllChem

# The ChEMBL web service sometimes drops a connection, never answers, or returns a server error.
# Retry each request a few times before giving up, so one network hiccup does not lose a whole run.
ATTEMPTS = 8
TIMEOUT = 60  # seconds per request
PAUSE = 10    # seconds between attempts


class ChemblUnavailable(RuntimeError):
    pass


def get(url):
    for attempt in range(1, ATTEMPTS + 1):
        try:
            r = requests.get(url, timeout=TIMEOUT)
            if r.status_code < 500:
                return r
            error = f"HTTP {r.status_code}"
        except (requests.Timeout, requests.ConnectionError) as e:
            error = f"{type(e).__name__}: {e}"
        if attempt == ATTEMPTS:
            raise ChemblUnavailable(f"ChEMBL did not answer after {ATTEMPTS} attempts ({error})")
        print(f"attempt {attempt}/{ATTEMPTS} failed ({error}); retrying in {PAUSE} s", file=sys.stderr)
        time.sleep(PAUSE)

def calculate_similarity(ref_mol, mol_list):
    ref_fp = AllChem.GetMorganFingerprint(ref_mol, 2)
    mol_fps = [AllChem.GetMorganFingerprint(mol, 2) for mol in mol_list]
    similarities = [
        DataStructs.TanimotoSimilarity(ref_fp, mol_fp) for mol_fp in mol_fps
    ]
    return similarities


def sort_molecules_by_similarity(ref_mol, mol_list):
    similarities = calculate_similarity(ref_mol, mol_list)
    paired = list(zip(mol_list, similarities))
    paired.sort(key=lambda x: (-x[1], Chem.MolToSmiles(x[0], canonical=True)))
    sorted_mols = [mol for mol, sim in paired]
    return sorted_mols


class ChemblSampler(object):
    def __init__(self):
        pass

    def _run_chembl_sampler(self, origin_smiles: str, similarity: float = 40):
        url_smiles = urllib.parse.quote(origin_smiles)
        url = f"https://www.ebi.ac.uk/chembl/api/data/similarity/{url_smiles}/{similarity}?format=json"
        reply = get(url)
        try:
            data = reply.json()
        except:
            return []
        smiles = [
            d["molecule_structures"]["canonical_smiles"]
            for d in data["molecules"]
            if d.get("molecule_structures") and d["molecule_structures"].get("canonical_smiles")
        ]  # ChEMBL returns some records without a structure (molecule_structures is None)
        smiles = list(set(smiles))
        return smiles

    def _sample(self, origin_smiles):
        sampled_smiles = self._run_chembl_sampler(origin_smiles=origin_smiles)
        std_smiles = []
        for smi in sampled_smiles:
            mol = Chem.MolFromSmiles(smi)
            if mol is None:
                continue
            try:
                mol = standardise.run(mol)
            except:
                continue
            std_smiles += [Chem.MolToSmiles(mol)]
        return std_smiles

    def _sort_smiles(self, origin_smiles, sampled_smiles):
        ref_mol = Chem.MolFromSmiles(origin_smiles)
        if len(sampled_smiles) == 0:
            return []
        mol_list = []
        for smi in sampled_smiles:
            mol = Chem.MolFromSmiles(smi)
            if mol is None:
                continue
            mol_list += [mol]
        sorted_mols = sort_molecules_by_similarity(ref_mol, mol_list)
        sorted_smiles = []
        for m in sorted_mols:
            if m is None:
                continue
            sorted_smiles += [Chem.MolToSmiles(m)]
        return sorted_smiles

    def sample(self, origin_smiles):
        sampled_smiles = []
        sampled_smiles += self._sample(origin_smiles)
        sampled_smiles = list(set(sampled_smiles))
        sampled_smiles_ordered = self._sort_smiles(origin_smiles, sampled_smiles)
        sampled_smiles_selected = sampled_smiles_ordered[:100]
        if len(sampled_smiles_selected) < 100:
            sampled_smiles_selected.extend([None] * (100 - len(sampled_smiles_selected)))
        return sampled_smiles_selected