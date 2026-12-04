"""Habitat and phenotype covariates per genome from NCBI isolation source (GTDB metadata), BacDive isolation categories and the
Madin et al. trait table. usage: lifestyle_classify.py lifestyle.tsv bacdive_isolation_sources.csv cov_dt2.tsv out_cov.tsv"""
import sys, csv, re, collections
life, bd, cov, out = sys.argv[1:5]
HOST = r'gut|fec[ae]|faec|stool|rumen|caec|cecum|cecal|intestin|colon|ileum|oral|saliva|plaque|mouth|tongue|skin|blood|urine|vagin|lung|sputum|nasal|human|homo sapiens|patient|clinical|mouse|mice|murine|\brat\b|pig|swine|cattle|cow|bovine|sheep|goat|chicken|poultry|rabbit|horse|dog|cat\b|canine|feline|termite|insect|aphid|beetle|\bant\b|bee\b|honeybee|mosquito|fly\b|tick|nematode|worm|coral|sponge|ascidian|tunicate|mussel|clam|oyster|snail|fish|shrimp|symbio|host|animal|bird|hindgut|midgut|foregut|crop\b|larva|hemolymph|bacteriome|gill|trophosome|amoeba|ciliate|protist'
PLANT = r'rhizo|root|leaf|phyllo|plant|nodule|stem\b|seed|endophyt|xylem|phloem|moss|lichen|alga|seaweed|kelp|seagrass'
AQUA = r'seawater|sea water|marine|ocean|lake|river|freshwater|groundwater|aquifer|pond|spring|water column|estuar|brine|hydrothermal|pelagic|plankton|\bwater\b|fjord|stream|cold seep|trench|vent\b'
SOIL = r'soil|sediment|permafrost|peat|mud|sand|desert|cave|rock|mine|tailing|crust|compost|mat\b|microbial mat'
ENG = r'sludge|bioreactor|reactor|wastewater|waste water|digest|ferment|enrichment|treatment plant|biogas|landfill|sewage|industrial|food|cheese|milk|dairy|culture'
def cls(s):
    s = s.lower()
    if s in ('none', '', 'unknown', 'missing', 'not applicable', 'not collected', 'not provided', 'na', 'metagenome'): return None
    for name, pat in (('host', HOST), ('plant', PLANT), ('eng', ENG), ('aqua', AQUA), ('soil', SOIL)):
        if re.search(pat, s): return name
    return 'other'
# BacDive: fraction of strains of a species with a #Host category
B = collections.defaultdict(lambda: [0, 0]); cur = None; ids = {}
for r in csv.reader(open(bd, encoding='utf-8', errors='replace')):
    if r[0] == 'ID': continue
    if r[1]: ids[r[0]] = ' '.join(r[1].split()[:2]); B[ids[r[0]]][1] += 1; cur = [r[0], False]
    if cur and r[0] == cur[0] and not cur[1] and r[6].startswith('#Host'): B[ids[r[0]]][0] += 1; cur[1] = True
R = {r['acc']: r for r in csv.DictReader(open(life), delimiter='\t')}
def f(x): return 'NA' if x is None else str(x)
cnt = collections.Counter()
with open(out, 'w') as o:
    for k, l in enumerate(open(cov)):
        c = l.rstrip('\n').split('\t')
        if k == 0: o.write('\t'.join(c + ['host_iso', 'aqua_iso', 'soil_iso', 'eng_iso', 'plant_iso', 'host_bd', 'host_any', 'mag', 'aerobe', 'spore', 'motile', 'grampos', 'cell_d1', 'opt_ph', 'tt4']) + '\n'); continue
        r = R[c[0]]; h = cls(r['ncbi_isolation_source']); cnt[h] += 1
        one = lambda name: None if h is None else int(h == name)
        sp = ' '.join(r['ncbi_organism_name'].replace('Candidatus ', '').split()[:2]); b = B.get(sp)
        hb = None if not b or b[1] == 0 else (1 if b[0] / b[1] >= 0.5 else 0)
        ha = 1 if (h == 'host' or hb == 1) else (0 if (h not in (None, 'host') or hb == 0) else None)
        mag = None if r['ncbi_genome_category'] == '' else int(r['ncbi_genome_category'] != 'none')
        m = r['madin_metabolism']; ae = 1 if m in ('aerobic', 'obligate aerobic') else 0 if m in ('anaerobic', 'obligate anaerobic') else None
        yn = lambda v, y, n: 1 if v in y else 0 if v in n else None
        num = lambda v: None if v in ('NA', '') else float(v)
        o.write('\t'.join(c + [f(x) for x in (one('host'), one('aqua'), one('soil'), one('eng'), one('plant'), hb, ha, mag, ae,
            yn(r['madin_sporulation'], ('yes',), ('no',)), yn(r['madin_motility'], ('yes', 'flagella', 'gliding', 'axial filament'), ('no',)),
            yn(r['madin_gram_stain'], ('positive',), ('negative',)), num(r['madin_d1_lo']), num(r['madin_optimum_ph']), int(r['ncbi_translation_table'] in ('4', '25')))]) + '\n')
print(cnt)
