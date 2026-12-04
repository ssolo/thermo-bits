#!/usr/bin/env python3
"""ESM-IF1 (inverse folding, backbone only) scores for folded sequences, as a second model next to ProSST.
usage: esmif_score.py <set dir with seqs.fa, pdb/> <slice K> <slices NT> <out.npz> [batch tokens]
For every protein two [L, 20] tables, columns in the order ACDEFGHIKLMNPQRSTVWY:
  lp_wt    one pass: log p(a at i | backbone, native residues before i), renormalised over the 20 amino acids; the
           native entries sum to the log-likelihood of the sequence given the backbone (the native at i is never seen)
  lp_full  log p(sequence with a at i | backbone) - log p(native sequence | backbone): the whole sequence is scored
           again for each of the 19 L substitutions (the mode used for ESM-IF1 in ProteinGym); native entries are 0
Backbone N, CA, C of chain A from the OmegaFold model, B-factor column kept as confidence. ASCII only."""
import sys, os, argparse, numpy as np, torch
torch.serialization.add_safe_globals([argparse.Namespace])
import biotite.structure as _bs
if not hasattr(_bs, 'filter_backbone'): _bs.filter_backbone = _bs.filter_peptide_backbone   # name used by fair-esm 2.0.0, renamed in biotite 1.x
import esm, esm.inverse_folding
from esm.inverse_folding.util import CoordBatchConverter
S, K, NT, out = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]; BR = int(sys.argv[5]) if len(sys.argv) > 5 else 300000
AA = 'ACDEFGHIKLMNPQRSTVWY'
T3 = dict(ALA='A', CYS='C', ASP='D', GLU='E', PHE='F', GLY='G', HIS='H', ILE='I', LYS='K', LEU='L', MET='M', ASN='N', PRO='P', GLN='Q',
          ARG='R', SER='S', THR='T', VAL='V', TRP='W', TYR='Y')
def backbone(f):
    R = {}; order = []
    for l in open(f):
        if l[:4] != 'ATOM': continue
        at = l[12:16].strip()
        if at not in ('N', 'CA', 'C'): continue
        k = (l[21], l[22:27])
        if k not in R: R[k] = {'res': l[17:20]}; order.append(k)
        R[k][at] = [float(l[30:38]), float(l[38:46]), float(l[46:54])]; R[k]['b'] = float(l[60:66])
    xyz = np.array([[R[k][a] for a in ('N', 'CA', 'C')] for k in order], dtype=np.float32)
    return xyz, ''.join(T3.get(R[k]['res'], 'X') for k in order), np.array([R[k]['b'] for k in order], dtype=np.float32)
rec = [l.strip() for l in open(S + '/seqs.fa')]
rec = sorted(zip(rec[0::2], rec[1::2]), key=lambda r: (len(r[1]), r[0]))[K::NT]
model, alphabet = esm.pretrained.esm_if1_gvp4_t16_142M_UR50()
model = model.cuda().eval(); conv = CoordBatchConverter(alphabet)
aidx = torch.tensor([alphabet.get_idx(a) for a in AA]).cuda()
names, lens, nat, plddt, WT, FULL = [], [], [], [], [], []; skipped = 0
for p, (h, s) in enumerate(rec):
    f = '%s/pdb/%s.pdb' % (S, h[1:])
    if not os.path.exists(f): skipped += 1; continue
    xyz, sq, b = backbone(f)
    if sq != s or any(c not in AA for c in s): skipped += 1; print('skip', h, len(sq), len(s), flush=True); continue
    L = len(s)
    with torch.no_grad():
        coords, conf, _, tokens, pad = conv([(xyz, None, s)], device='cuda')
        enc = model.encoder(coords, pad, conf)
        def dec(x):
            n = x.shape[0]
            eo = {'encoder_out': [enc['encoder_out'][0].expand(-1, n, -1)], 'encoder_padding_mask': [enc['encoder_padding_mask'][0].expand(n, -1)]}
            with torch.autocast('cuda', dtype=torch.float16):
                lg, _ = model.decoder(x[:, :-1], encoder_out=eo)
            return torch.log_softmax(lg.float().transpose(1, 2), -1)          # [n, T, V], T = L + 1 (residues, then end)
        lp0 = dec(tokens)[0, :L]                                              # [L, V]
        tgt = tokens[0, 1:L + 1]
        assert bool((tgt == aidx[torch.tensor([AA.index(c) for c in s]).cuda()]).all())
        ll0 = lp0[torch.arange(L), tgt].sum()
        wt = torch.log_softmax(lp0[:, aidx], -1).cpu().numpy().astype(np.float16)
        full = torch.zeros(L * 20).cuda(); bs = max(1, BR // (L + 1))
        pos = torch.arange(L).cuda().repeat_interleave(20); alt = aidx.repeat(L)
        for a in range(0, L * 20, bs):
            pi, ai = pos[a:a + bs], alt[a:a + bs]; n = len(pi)
            x = tokens.repeat(n, 1); x[torch.arange(n), pi + 1] = ai
            lp = dec(x)[:, :L]
            full[a:a + n] = lp.gather(2, x[:, 1:L + 1, None])[..., 0].sum(1) - ll0
    full = full.view(L, 20).cpu().numpy()
    ni = np.array([AA.index(c) for c in s], dtype=np.int8)
    full[np.arange(L), ni] = 0.0
    names.append(h[1:]); lens.append(L); nat.append(ni); plddt.append(b); WT.append(wt); FULL.append(full.astype(np.float16))
    if p % 50 == 0: print(p, len(rec), L, 'log p(native) per residue %.3f' % (float(ll0) / L), flush=True)
np.savez(out + '.part.npz', names=np.array(names), lens=np.array(lens), nat=np.concatenate(nat), plddt=np.concatenate(plddt),
         lp_wt=np.concatenate(WT), lp_full=np.concatenate(FULL))
os.replace(out + '.part.npz', out)
print('proteins %d skipped %d' % (len(names), skipped)); print('SCORE_DONE')
