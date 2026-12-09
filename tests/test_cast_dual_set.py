import unittest
from itertools import combinations
from pycasta2 import cast_alpha as candidate

def fixture():
    return dict(ok=True,alpha_all_dimensions_exported=True,index_space='input_atoms',
        zero_face_predicates=[],equal_power_flow_faces=[],cells_idx=[[0,1,2,3]],
        alpha_vertex_rows=[[i,False] for i in range(4)],alpha_edge_rows=[[i,j,False] for i,j in combinations(range(4),2)],
        tetra_in_alpha=[False],face_in_alpha=[[False]*4],exterior=1,successors=[[],[]],
        neighbors=[[1]*4],outside_ancestors=[],pocket_tetra_components=[[0]])

class AuditTests(unittest.TestCase):
    def test_full_dual_includes_mouth(self):
        r=candidate.reconstruct(fixture())['regions'][0]
        self.assertEqual([len(r['dual_set'][k]) for k in candidate.NAMES],[4,6,4,1])
        self.assertEqual([len(r['interior_dual_set'][k]) for k in candidate.NAMES],[0,0,0,1])
        self.assertEqual(r['n_mouths'],1)
        for k in candidate.NAMES:
            full={tuple(x) for x in r['dual_set'][k]}
            internal={tuple(x) for x in r['interior_dual_set'][k]}
            mouths={tuple(x) for m in r['mouths'] for x in m[k]}
            self.assertEqual(full,internal|mouths)
            self.assertFalse(internal & mouths)
    def test_interior_matches_frozen_single_tetra_expectation(self):
        r=candidate.reconstruct(fixture())['regions'][0]
        expected={'vertices':[],'edges':[],'triangles':[],'tetrahedra':[[0,1,2,3]]}
        self.assertEqual(r['interior_dual_set'],expected)
        self.assertEqual(r['tetra_indices'],[0])
        self.assertEqual(r['closure_boundary']['triangles'],[list(f) for f in combinations(range(4),3)])
        self.assertEqual(r['n_mouths'],1)
    def test_schema_is_explicit(self):
        self.assertEqual(candidate.reconstruct(fixture())['topology_schema'],'cast-region-dual-v2')
    def test_legacy_schema_rejected(self):
        import copy
        a=candidate.reconstruct(fixture());b=copy.deepcopy(a);b.pop('topology_schema')
        self.assertFalse(candidate.compare(a,b)['matches_reference_topology'])
    def test_cavity(self):
        g=fixture();g['alpha_vertex_rows']=[[i,True] for i in range(4)]
        g['alpha_edge_rows']=[[i,j,True] for i,j in combinations(range(4),2)]
        g['face_in_alpha']=[[True]*4]
        r=candidate.reconstruct(g)['regions'][0]
        self.assertEqual(r['classification'],'cavity');self.assertEqual(r['n_mouths'],0)
    def test_degenerate_rejected(self):
        g=fixture();g['ok']=False
        with self.assertRaises(ValueError):candidate.reconstruct(g)
    def test_connector_labels(self):
        self.assertEqual([candidate.classify_mouth_count(i) for i in range(4)],['cavity','pocket','simple_connector','multiple_connector'])
    def test_compare_detects_label(self):
        import copy
        a=candidate.reconstruct(fixture());b=copy.deepcopy(a);b['regions'][0]['classification']='wrong'
        self.assertFalse(candidate.compare(a,b)['matches_reference_topology'])
if __name__=='__main__':unittest.main()
