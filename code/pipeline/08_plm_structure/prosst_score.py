#!/usr/bin/env python3
"""ProSST-2048 amino acid log-probabilities for folded sequences.
usage: prosst_score.py <prosst model dir> <tokens.npz from prosst_fast.py> <out.npz> [batch residues]
For every protein (sequence + structure tokens of its own model) three [L, 20] tables of log-probabilities, columns in
the order ACDEFGHIKLMNPQRSTVWY, renormalised over the 20 amino acids:
  lp_wt    one pass, nothing masked (the mode ProSST uses for mutation effects: log p(mutant) - log p(native))
  lp_mask  position i masked in the sequence, structure tokens kept (L passes): the native residue is not seen
  lp_shuf  as lp_mask but with the structure tokens of the protein permuted: control for what the structure adds
Ids: sequence <cls>=1, <eos>=2, amino acids 3..22, <mask>=24; structure tokens are the k-means index + 3, with 1 and 2 at
the ends (ss_vocab_size 2051 = 2048 + 3). ASCII only."""
import sys, numpy as np, torch
from transformers import AutoModelForMaskedLM
mdir, tokf, out = sys.argv[1:4]; BR = int(sys.argv[4]) if len(sys.argv) > 4 else 60000
AA = 'ACDEFGHIKLMNPQRSTVWY'; A2I = {a: i + 3 for i, a in enumerate(AA)}
Z = np.load(tokf); names, lens = Z['names'], Z['lens']; off = np.concatenate([[0], np.cumsum(lens)])
seq = Z['seq'].tobytes().decode(); tok = Z['tok'].astype(np.int64)
model = AutoModelForMaskedLM.from_pretrained(mdir, trust_remote_code=True).cuda().eval()
rng = np.random.default_rng(3)
def run(ids, ss):
    with torch.no_grad(), torch.autocast('cuda', dtype=torch.float16):
        lg = model(input_ids=ids, ss_input_ids=ss, attention_mask=torch.ones_like(ids)).logits
    return torch.log_softmax(lg[..., 3:23].float(), -1)
res = {k: [] for k in ('lp_wt', 'lp_mask', 'lp_shuf')}
for p in range(len(names)):
    L = int(lens[p]); s = seq[off[p]:off[p] + L]; t = tok[off[p]:off[p] + L]
    ids = torch.tensor([1] + [A2I[c] for c in s] + [2]).cuda()
    for key, tt in (('wt', t), ('mask', t), ('shuf', rng.permutation(t))):
        ss = torch.tensor([1] + [int(x) + 3 for x in tt] + [2]).cuda()
        if key == 'wt':
            res['lp_wt'].append(run(ids[None], ss[None])[0, 1:-1].cpu().numpy().astype(np.float16)); continue
        o = np.zeros((L, 20), np.float16); bs = max(1, BR // (L + 2))
        for a in range(0, L, bs):
            idx = torch.arange(a, min(L, a + bs)).cuda()
            x = ids[None].repeat(len(idx), 1); x[torch.arange(len(idx)), idx + 1] = 24
            o[a:a + len(idx)] = run(x, ss[None].repeat(len(idx), 1))[torch.arange(len(idx)), idx + 1].cpu().numpy()
        res['lp_' + key].append(o)
    if p % 50 == 0: print(p, len(names), flush=True)
nat = np.array([A2I[c] - 3 for c in seq], dtype=np.int8)
np.savez(out + '.part.npz', names=names, lens=lens, nat=nat, plddt=Z['plddt'], tok=Z['tok'], **{k: np.concatenate(v) for k, v in res.items()})
import os; os.replace(out + '.part.npz', out)
m = lambda k: float(np.concatenate(res[k]).astype(np.float32)[np.arange(len(nat)), nat].mean())
print('mean log p(native): wt %.3f mask %.3f shuffled structure %.3f' % (m('lp_wt'), m('lp_mask'), m('lp_shuf')))
print('SCORE_DONE')
