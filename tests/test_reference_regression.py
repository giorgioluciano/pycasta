import gzip, hashlib, json, random, unittest
from pathlib import Path
from pycasta2 import cast_alpha

REF = Path(__file__).resolve().parent / 'data' / 'reference' / '1fkf_baseline'
CASES = {
    'legacy_element': ('complex_legacy_element.json.gz', 'topology_v2_legacy_element.json', 11, 29,
        ['multiple_connector'] + ['pocket'] * 7 + ['cavity', 'pocket', 'pocket']),
    'richards_vadar14_plus1p4': ('complex_richards_vadar14_plus1p4.json.gz', 'topology_v2_richards_vadar14_plus1p4.json', 5, 4,
        ['pocket', 'cavity', 'pocket', 'cavity', 'simple_connector']),
}
SECTIONS = ('dual_set', 'interior_dual_set', 'closure_boundary')
NAMES = cast_alpha.NAMES


def load_case(name):
    gz, top = CASES[name][:2]
    raw = gzip.decompress((REF / gz).read_bytes())
    ref = json.loads((REF / top).read_text(encoding='utf-8-sig'))
    return raw, json.loads(raw.decode('utf-8-sig')), ref


def relabel(g, perm):
    h = json.loads(json.dumps(g))
    h['cells_idx'] = [[perm[a] for a in cell] for cell in g['cells_idx']]
    h['alpha_vertex_rows'] = [[perm[a], v] for a, v in g['alpha_vertex_rows']]
    h['alpha_edge_rows'] = [[perm[a], perm[b], v] for a, b, v in g['alpha_edge_rows']]
    return h


def n_labels(g):
    biggest = max(max(c) for c in g['cells_idx'])
    biggest = max([biggest] + [a for a, _ in g['alpha_vertex_rows']] + [max(r[:2]) for r in g['alpha_edge_rows']])
    return biggest + 1


def norm(sets, perm=None):
    f = (lambda s: tuple(sorted(perm[a] for a in s))) if perm else (lambda s: tuple(sorted(s)))
    return {k: {f(s) for s in sets[k]} for k in NAMES}


def mouth_keys(mouths, perm=None):
    f = (lambda s: tuple(sorted(perm[a] for a in s))) if perm else (lambda s: tuple(sorted(s)))
    return {tuple(frozenset(f(s) for s in m[k]) for k in NAMES) for m in mouths}


class FrozenTopologyRegression(unittest.TestCase):
    def test_fixture_hashes_match_provenance(self):
        for name in CASES:
            with self.subTest(name):
                raw, _, ref = load_case(name)
                self.assertEqual(hashlib.sha256(raw).hexdigest(), ref['provenance']['complex_sha256'])
                self.assertEqual(ref['topology_schema'], 'cast-region-dual-v2')

    def test_reconstruction_matches_frozen_reference(self):
        for name, (_, _, n_regions, n_mouths, classes) in CASES.items():
            with self.subTest(name):
                _, g, ref = load_case(name)
                report = cast_alpha.reconstruct(g)
                self.assertEqual(len(report['regions']), n_regions)
                self.assertEqual(sum(r['n_mouths'] for r in report['regions']), n_mouths)
                self.assertEqual([r['classification'] for r in report['regions']], classes)
                result = cast_alpha.compare(report, ref)
                self.assertTrue(result['matches_reference_topology'], result['differences'][:5])

    def test_atom_relabeling_invariance(self):
        for name in CASES:
            with self.subTest(name):
                _, g, ref = load_case(name)
                order = list(range(n_labels(g)))
                random.Random(20261126).shuffle(order)
                self.assertNotEqual(order, sorted(order))
                report = cast_alpha.reconstruct(relabel(g, order))
                by = {frozenset(r['tetra_indices']): r for r in ref['regions']}
                self.assertEqual(len(report['regions']), len(by))
                for r in report['regions']:
                    old = by[frozenset(r['tetra_indices'])]
                    for sec in SECTIONS:
                        self.assertEqual(norm(r[sec]), norm(old[sec], order), sec)
                    self.assertEqual(r['classification'], old['classification'])
                    self.assertEqual(r['n_mouths'], old['n_mouths'])
                    self.assertEqual(mouth_keys(r['mouths']), mouth_keys(old['mouths'], order))


if __name__ == '__main__':
    unittest.main()