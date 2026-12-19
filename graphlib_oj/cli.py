import argparse
import json
import sys
from math import isfinite
from pathlib import Path

from .flow import FlowNetwork,GlobalCuts
from .matching import Assignment,BipartiteGraph,GeneralMatching
from .model import DisjointSet,Graph,GraphPair
from .paths import DifferenceConstraints,ShortestPaths
from .structure import Coloring,GraphSets,Planarity
from .tours import Euler,MixedPostman,Postman,TravelingSalesman
from .traversal import Connectivity,Traversal,TwoSAT
from .trees import SpanningTrees,TreeIndex


def graph(data):
    directed=data.get('directed',False)
    return Graph(data['n'],data.get('edges',()),directed=directed)


def bipartite(data):
    return BipartiteGraph(data['left'],data['right'],data.get('edges',()))


def network(data):
    net=FlowNetwork(data['n'])
    for edge in data.get('edges',()):
        net.add_edge(*edge)
    return net


def sat(data):
    obj=TwoSAT(data['n'])
    for a,b in data.get('clauses',()):
        obj.add_clause(a,b)
    return obj


def graph_pair(data):
    obj=GraphPair(data['n'])
    for side,u,v in data.get('edges',()):
        obj.toggle(side,u,v)
    return obj


def disjoint_set(data):
    graph=Graph(data['n'])
    sets=DisjointSet(graph.n)
    for u,v in data.get('edges',()):
        sets.union(graph.vertex(u),graph.vertex(v))
    answers=[]
    for op,u,v in data.get('operations',()):
        graph.vertex(u)
        graph.vertex(v)
        if op=='union' or type(op) is int and op==0:
            sets.union(u,v)
        elif op=='same' or type(op) is int and op==1:
            answers.append(sets.find(u)==sets.find(v))
        else:
            raise ValueError('invalid disjoint-set operation')
    for u,v in data.get('queries',()):
        answers.append(sets.find(graph.vertex(u))==sets.find(graph.vertex(v)))
    return {'components':sets.count,'same':answers}


def pair_operations(pair,operations):
    result=[]
    for op,*args in operations:
        if op=='toggle':
            pair.toggle(*args)
        elif op=='complement':
            pair.complement(*args)
        elif op=='counts' and not args:
            result.append(pair.counts())
        else:
            raise ValueError('invalid graph-pair operation')
    return result


def combine(g,operation,other_edges=()):
    if operation=='complement':
        out=g.complement()
    else:
        out=g.combine(Graph(g.n,other_edges,directed=g.directed),operation)
    return {'n':out.n,'directed':out.directed,'edges':[(e.u,e.v) for e in out.edges]}


def with_path(result,target=None):
    values=vars(result).copy()
    if target is not None:
        values['path']=result.path_to(target)
    return values


def matching(obj,method='hk'):
    result=obj.maximum_matching(method)
    return {'size':len(result.pairs),'pairs':result.pairs}


def mst_bottleneck(t,u,v):
    forest=SpanningTrees(t).kruskal()
    edges=t.edges
    tree=Graph(t.n,((edges[i].u,edges[i].v,edges[i].weight) for i in forest.edges))
    largest=TreeIndex(tree).largest(u,v)
    return largest[0] if largest else None


def tree_queries(index,queries):
    return [{'lca':index.lca(u,v),'max_edge':max(index.largest(u,v),default=None)} for u,v in queries]


def postman_graph(data,directed):
    return Postman(Graph(data['n'],data.get('edges',()),directed=directed))


def complement_cover(graph):
    cover=graph.minimum_vertex_cover()
    left,right=set(cover['left']),set(cover['right'])
    return {'left':[u for u in range(graph.left) if u not in left],
            'right':[v for v in range(graph.right) if v not in right]}


def matching_pairs(pairs):
    return {'size':len(pairs),'pairs':pairs}


def graph_operations(data):
    g=graph(data)
    return combine(g,data['operation'],data.get('other_edges',()))


def graph_pair_operations(data):
    pair=graph_pair(data)
    return pair_operations(pair,data['operations'])


def bfs(data):
    solver=Traversal(graph(data))
    return with_path(solver.bfs(data['sources']),data.get('target'))


def dfs(data):
    return Traversal(graph(data)).dfs(data.get('source'))


def components(data):
    return Traversal(graph(data)).components(data.get('weak',False))


def bipartite_coloring(data):
    return Traversal(graph(data)).bipartite(data.get('method','bfs'))


def bipartite_coloring_dfs(data):
    return Traversal(graph(data)).bipartite('dfs')


def toposort(data):
    return Traversal(graph(data)).topological(data.get('method','kahn'))


def closure(data):
    return Traversal(graph(data)).closure(data.get('method','bfs'),data.get('queries'))


def isometric(data):
    return Traversal(graph(data)).isometric(data['vertices'])


def lowlink(data):
    return vars(Connectivity(graph(data)).lowlink(
        include_dfs_orientation=data.get('include_dfs_orientation',False),
        include_dfs_times=data.get('include_dfs_times',False)))


def dfscv(data):
    return Connectivity(graph(data)).dfscv()


def strong_orientation(data):
    return Connectivity(graph(data)).lowlink().orientation


def scc(data):
    return Connectivity(graph(data)).scc(data.get('method','tarjan'))


def two_sat(data):
    return sat(data).solve()


def euler(data):
    walk=Euler(graph(data)).walk(data.get('start'),data.get('circuit',False))
    return None if walk is None else vars(walk)


def dijkstra(data):
    solver=ShortestPaths(graph(data))
    result=solver.dijkstra(data['source'],data.get('mode','heap'),data.get('arity'))
    return with_path(result,data.get('target'))


def dary_dijkstra(data):
    solver=ShortestPaths(graph(data))
    result=solver.dijkstra(data['source'],'dary',data.get('arity'))
    return with_path(result,data.get('target'))


def dary_all_pairs(data):
    return ShortestPaths(graph(data)).dense_all_pairs(data.get('arity'),
                                                      reweight=data.get('reweight',False))


def zero_one_bfs(data):
    solver=ShortestPaths(graph(data))
    return with_path(solver.zero_one(data['source']),data.get('target'))


def dial(data):
    solver=ShortestPaths(graph(data))
    return with_path(solver.dial(data['source'],data.get('max_weight')),data.get('target'))


def bellman_ford(data):
    solver=ShortestPaths(graph(data))
    return with_path(solver.bellman_ford(data['source']),data.get('target'))


def dag_shortest(data):
    solver=ShortestPaths(graph(data))
    return with_path(solver.dag(data['source']),data.get('target'))


def floyd_warshall(data):
    return ShortestPaths(graph(data)).floyd_warshall()


def floyd_path(data):
    solver=ShortestPaths(graph(data))
    method=data.get('method','iterative')
    if 'queries' in data:
        return solver.floyd_paths(data['queries'],method)
    return solver.floyd_paths([(data['source'],data['target'])],method)[0]


def johnson(data):
    return ShortestPaths(graph(data)).johnson()


def min_plus_apsp(data):
    return ShortestPaths(graph(data)).min_plus()


def difference_constraints(data):
    return DifferenceConstraints(data['n'],data.get('constraints',())).solve()


def kruskal(data):
    solver=SpanningTrees(graph(data))
    return vars(solver.kruskal(data.get('maximum',False),data.get('buckets',False)))


def prim(data):
    solver=SpanningTrees(graph(data))
    return vars(solver.prim(data.get('maximum',False),data.get('dense',False),
                            matrix=data.get('matrix',False)))


def second_mst(data):
    return SpanningTrees(graph(data)).second(data.get('strict',False))


def query_tree(data):
    return tree_queries(TreeIndex(graph(data),data.get('root')),data['queries'])


def bottleneck(data):
    return mst_bottleneck(graph(data),data['u'],data['v'])


def hopcroft_karp(data):
    return matching(bipartite(data),'hk')


def kuhn(data):
    return matching(bipartite(data),'kuhn')


def bipartite_cover(data):
    return bipartite(data).minimum_vertex_cover()


def bipartite_independent(data):
    return complement_cover(bipartite(data))


def bipartite_edge_cover(data):
    return bipartite(data).minimum_edge_cover()


def hungarian(data):
    return Assignment(data['matrix']).solve(data.get('maximum',False))


def blossom(data):
    return matching_pairs(GeneralMatching(graph(data)).cardinality())


def weighted_perfect_matching(data):
    return GeneralMatching(graph(data)).perfect_min_weight()


def minimum_edge_cover(data):
    return GeneralMatching(graph(data)).minimum_edge_cover()


def dinic(data):
    return vars(network(data).dinic(data['s'],data['t']))


def edmonds_karp(data):
    return vars(network(data).edmonds_karp(data['s'],data['t']))


def ford_fulkerson(data):
    return vars(network(data).ford_fulkerson(data['s'],data['t']))


def min_cost_flow(data):
    return vars(network(data).min_cost(data['s'],data['t'],data.get('limit'),
                                      cycle_scope=data.get('cycle_scope','global')))


def edge_connectivity(data):
    return GlobalCuts(graph(data)).edge_connectivity()


def vertex_connectivity(data):
    return GlobalCuts(graph(data)).vertex_connectivity()


def maximal_matching(data):
    return GraphSets(graph(data)).maximal_matching()


def edge_dominating_set(data):
    return GraphSets(graph(data)).edge_dominating_set()


def vertex_cover_approx(data):
    return GraphSets(graph(data)).vertex_cover()


def greedy_independent(data):
    return GraphSets(graph(data)).greedy('independent')


def dominating_set_greedy(data):
    return GraphSets(graph(data)).greedy('set-cover')


def dominating_set_textbook(data):
    return GraphSets(graph(data)).greedy('remaining-degree')


def vertex_coloring(data):
    return Coloring(graph(data)).vertices()


def misra_gries(data):
    return Coloring(graph(data)).misra_gries()


def dcec(data):
    return Coloring(graph(data)).dcec()


def bipartite_edge_coloring(data):
    return bipartite(data).edge_coloring()


def planarity_dmp(data):
    return Planarity(graph(data)).dmp()


def planarity_lr(data):
    return Planarity(graph(data)).left_right()


def tsp_nearest(data):
    return TravelingSalesman(data['matrix']).nearest(data.get('start',0),data.get('two_opt',False))


def tsp_double_tree(data):
    return TravelingSalesman(data['matrix']).christofides(data.get('start',0),True)


def christofides(data):
    return TravelingSalesman(data['matrix']).christofides(data.get('start',0))


def held_karp(data):
    return TravelingSalesman(data['matrix']).held_karp(data.get('start',0))


def postman_undirected(data):
    return vars(postman_graph(data,False).solve())


def postman_directed(data):
    return vars(postman_graph(data,True).solve())


def postman_mixed(data):
    walk=MixedPostman(data['n'],data.get('edges',())).solve()
    return None if walk is None else vars(walk)


COMMANDS={
    # 3-1
    'graph-ops':graph_operations,
    # 3-2
    'dfs':dfs,
    'components':components,
    'lowlink':lowlink,
    'dfscv':dfscv,
    'bfs':bfs,
    # 3-3
    'bipartite':bipartite_coloring,
    'bipartite-coloring':bipartite_coloring_dfs,
    'euler':euler,
    # 3-4
    'vertex-connectivity':vertex_connectivity,
    'edge-connectivity':edge_connectivity,
    # 3-5
    'kuhn':kuhn,
    'hopcroft-karp':hopcroft_karp,
    'blossom':blossom,
    # 3-6
    'bellman-ford':bellman_ford,
    'toposort':toposort,
    'dag-shortest':dag_shortest,
    'dijkstra':dijkstra,
    'difference-constraints':difference_constraints,
    # 3-7
    'min-plus-apsp':min_plus_apsp,
    'floyd-warshall':floyd_warshall,
    'floyd-path':floyd_path,
    'closure':closure,
    'johnson':johnson,
    'dary-dijkstra':dary_dijkstra,
    'dary-all-pairs':dary_all_pairs,
    # 3-8
    'prim':prim,
    'kruskal':kruskal,
    'postman-undirected':postman_undirected,
    # 3-9
    'tsp-nearest':tsp_nearest,
    'christofides':christofides,
    'strong-orientation':strong_orientation,
    'scc':scc,
    # 3-10
    'ford-fulkerson':ford_fulkerson,
    # 3-11
    'maximal-matching':maximal_matching,
    'minimum-edge-cover':minimum_edge_cover,
    'edge-dominating-set':edge_dominating_set,
    'bipartite-edge-cover':bipartite_edge_cover,
    'bipartite-cover':bipartite_cover,
    'bipartite-independent':bipartite_independent,
    'vertex-cover-2approx':vertex_cover_approx,
    'greedy-independent':greedy_independent,
    'dominating-set-textbook':dominating_set_textbook,
    # 3-12
    'misra-gries':misra_gries,
    'dcec':dcec,
    'vertex-coloring':vertex_coloring,
    # 3-13
    'planarity-dmp':planarity_dmp,
    # Extensions
    'graph-pair':graph_pair_operations,
    'isometric':isometric,
    'disjoint-set':disjoint_set,
    'tree-queries':query_tree,
    'mst-bottleneck':bottleneck,
    'second-mst':second_mst,
    '2sat':two_sat,
    'zero-one-bfs':zero_one_bfs,
    'dial':dial,
    'hungarian':hungarian,
    'weighted-perfect-matching':weighted_perfect_matching,
    'edmonds-karp':edmonds_karp,
    'dinic':dinic,
    'min-cost-flow':min_cost_flow,
    'dominating-set-greedy':dominating_set_greedy,
    'bipartite-edge-coloring':bipartite_edge_coloring,
    'planarity-lr':planarity_lr,
    'tsp-double-tree':tsp_double_tree,
    'held-karp':held_karp,
    'postman-directed':postman_directed,
    'postman-mixed':postman_mixed,
}


def normalize(value):
    if isinstance(value,dict):
        return {k:normalize(v) for k,v in value.items()}
    if isinstance(value,(list,tuple)):
        return [normalize(v) for v in value]
    if isinstance(value,float) and not isfinite(value):
        return None
    return value


def run(name,data):
    if not isinstance(data,dict):
        raise ValueError('input must be a JSON object')
    command=COMMANDS.get(name)
    if command is None:
        raise ValueError(f'unknown algorithm: {name}')
    return normalize(command(data))


def algorithm_name(value):
    if value in COMMANDS:
        return value
    if value.isascii() and value.isdecimal() and len(value)<=2:
        number=int(value)
        if 1<=number<=len(COMMANDS):
            return list(COMMANDS)[number-1]
    raise argparse.ArgumentTypeError(f'unknown algorithm: {value!r}. Use list --numbered to see available IDs.')


def examples():
    return json.loads(Path(__file__).with_name('examples.json').read_text(encoding='utf-8'))


def main(argv=None):
    parser=argparse.ArgumentParser(description='NJU graph algorithm library')
    sub=parser.add_subparsers(dest='command',required=True)
    listing=sub.add_parser('list',help='list algorithm IDs in course order')
    listing.add_argument('--numbered',action='store_true',help='show the number before each ID')
    solver=sub.add_parser('run',help='run one algorithm with a JSON object')
    solver.add_argument('algorithm',type=algorithm_name,metavar='ID_OR_NUMBER')
    solver.add_argument('input',nargs='?',default='-',help='UTF-8 JSON path, or - for stdin')
    demo=sub.add_parser('example',help='print a runnable JSON input for the algorithm')
    demo.add_argument('algorithm',type=algorithm_name,metavar='ID_OR_NUMBER')
    sub.add_parser('check',help='run all bundled example cases and check their expected results')
    args=parser.parse_args(argv)
    try:
        if args.command=='list':
            for number,name in enumerate(COMMANDS,1):
                print(f'{number:02d} {name}' if args.numbered else name)
            return 0
        if args.command=='example':
            print(json.dumps(examples()[args.algorithm]['input'],ensure_ascii=True,indent=2))
            return 0
        if args.command=='check':
            cases=examples()
            if set(cases)!=set(COMMANDS):
                raise ValueError('example coverage differs from the algorithm registry')
            variants=0
            for name in COMMANDS:
                case=cases[name]
                alternatives=case.get('variants',[])
                variants+=len(alternatives)
                for number,sample in enumerate([case]+alternatives,1):
                    try:
                        actual={'expected':run(name,sample['input'])}
                    except (TypeError,ValueError) as error:
                        actual={'error':str(error)}
                    expected={key:sample[key] for key in ('expected','error') if key in sample}
                    if actual!=expected:
                        print(f'{name} case {number}: expected {expected!r}, got {actual!r}',
                              file=sys.stderr)
                        return 1
            print(f'PASS {len(cases)} algorithm examples')
            if variants:
                print(f'PASS {variants} additional variant examples')
            return 0
        if args.input=='-':
            data=json.load(sys.stdin)
        else:
            data=json.loads(Path(args.input).read_text(encoding='utf-8-sig'))
        print(json.dumps(run(args.algorithm,data),ensure_ascii=True,allow_nan=False))
        return 0
    except (KeyError,ValueError,TypeError,OverflowError,OSError,ImportError) as error:
        print(f'error: {error}',file=sys.stderr)
        return 2
