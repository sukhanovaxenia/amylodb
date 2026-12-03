from amylodb.graph_identity import resolve_interactions


def graph_fixture():
    node = dict(id='source', level='protein', provenance='mined', uniprot_id='P06702')
    return dict(nodes=[node], edges=[], stats={})


def test_confirmed_partner_and_duplicate():
    graph = graph_fixture()
    resolved = resolve_interactions(graph, {'source':'Homo sapiens'}, [('source','S100A8')]*2)
    edge, = resolved['edges']
    target, = [n for n in resolved['nodes'] if n['id']==edge['target']]
    assert target['uniprot_id']=='P05109'
    assert target['is_amyloid'] is None
    assert resolved['stats']['interaction_decisions']=={'verified':1,'duplicate_verified':1}
    assert edge['source_string'] != edge['target_string']


def test_unknown_assertion_cannot_create_edge():
    graph = graph_fixture()
    resolve_interactions(graph, {'source':'Mus musculus'}, [('source','S100A8')])
    assert not graph['edges']
    assert len(graph['interaction_audit'])==1
