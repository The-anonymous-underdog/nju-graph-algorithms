import argparse
import json
import sys
from dataclasses import asdict,dataclass,is_dataclass
from importlib.resources import files
from math import isfinite
from operator import methodcaller
from pathlib import Path

from .flow import FlowNetwork,GlobalCuts
from .matching import Assignment,BipartiteGraph,GeneralMatching
from .model import DisjointSet,Graph,GraphPair
from .paths import DifferenceConstraints,ShortestPaths
from .structure import Coloring,GraphSets,Planarity
from .tours import Euler,MixedPostman,Postman,TravelingSalesman
from .traversal import Connectivity,Traversal,TwoSAT
from .trees import SpanningTrees,TreeIndex


@dataclass(frozen=True)
class Command:
    build: object
    method: object
    required: tuple=()
    optional: tuple=()

    def run(self,data):
        obj=self.build(data)
        return self.method(obj,**{k:data[k] for k in self.required},
                           **{k:data[k] for k in self.optional if k in data})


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
    return {'components':sets.count,'same':[sets.find(graph.vertex(u))==sets.find(graph.vertex(v))
                                            for u,v in data.get('queries',())]}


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


def dijkstra_mode(paths,source,mode,arity=None,target=None):
    result=paths.dijkstra(source,mode,arity)
    return with_path(result,target)


def with_path(result,target=None):
    values=asdict(result)
    if target is not None:
        values['path']=result.path_to(target)
    return values


def g_command(cls,method,required=(),optional=()):
    return Command(lambda d:cls(graph(d)),methodcaller_for(method),required,optional)


def methodcaller_for(method):
    def invoke(obj,**kwargs):
        return methodcaller(method,**kwargs)(obj)
    return invoke


def path_command(method,optional=()):
    def invoke(obj,source,target=None,**kwargs):
        return with_path(getattr(obj,method)(source,**kwargs),target)
    return Command(lambda d:ShortestPaths(graph(d)),invoke,('source',),('target',)+optional)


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


def small_tsp(d):
    return TravelingSalesman(d['matrix'])


def flow_command(method,optional=()):
    return Command(network,methodcaller_for(method),('s','t'),optional)


def postman_graph(data,directed):
    return Postman(Graph(data['n'],data.get('edges',()),directed=directed))


COMMANDS={
    'disjoint-set':Command(disjoint_set,lambda result:result),
    'graph-ops':Command(graph,combine,('operation',),('other_edges',)),
    'graph-pair':Command(graph_pair,pair_operations,('operations',)),
    'bfs':Command(lambda d:Traversal(graph(d)),lambda g,sources,target=None:with_path(g.bfs(sources),target),
                  ('sources',),('target',)),
    'dfs':g_command(Traversal,'dfs',optional=('source',)),
    'components':g_command(Traversal,'components',optional=('weak',)),
    'bipartite':g_command(Traversal,'bipartite'),
    'toposort':g_command(Traversal,'topological',optional=('method',)),
    'closure':g_command(Traversal,'closure',optional=('method',)),
    'isometric':g_command(Traversal,'isometric',('vertices',)),
    'lowlink':g_command(Connectivity,'lowlink'),
    'strong-orientation':Command(lambda d:Connectivity(graph(d)),lambda g:g.lowlink().orientation),
    'scc':g_command(Connectivity,'scc',optional=('method',)),
    '2sat':Command(sat,methodcaller_for('solve')),
    'euler':g_command(Euler,'walk',optional=('start','circuit')),
    'dijkstra':path_command('dijkstra',('mode','arity')),
    'dary-dijkstra':Command(lambda d:ShortestPaths(graph(d)),
                            lambda g,source,arity=None,target=None:dijkstra_mode(g,source,'dary',arity,target),
                            ('source',),('arity','target')),
    'dary-all-pairs':g_command(ShortestPaths,'dense_all_pairs',optional=('arity',)),
    'zero-one-bfs':path_command('zero_one'),
    'dial':path_command('dial',('max_weight',)),
    'bellman-ford':path_command('bellman_ford'),
    'dag-shortest':path_command('dag'),
    'floyd-warshall':g_command(ShortestPaths,'floyd_warshall'),
    'floyd-path':g_command(ShortestPaths,'floyd_path',('source','target')),
    'johnson':g_command(ShortestPaths,'johnson'),
    'min-plus-apsp':g_command(ShortestPaths,'min_plus'),
    'difference-constraints':Command(lambda d:DifferenceConstraints(d['n'],d.get('constraints',())),
                                     methodcaller_for('solve')),
    'kruskal':g_command(SpanningTrees,'kruskal',optional=('maximum','buckets')),
    'prim':g_command(SpanningTrees,'prim',optional=('maximum','dense')),
    'second-mst':g_command(SpanningTrees,'second',optional=('strict',)),
    'tree-queries':Command(lambda d:TreeIndex(graph(d)),tree_queries,('queries',)),
    'mst-bottleneck':Command(graph,mst_bottleneck,('u','v')),
    'hopcroft-karp':Command(bipartite,matching),
    'kuhn':Command(bipartite,lambda g:matching(g,'kuhn')),
    'bipartite-cover':Command(bipartite,methodcaller_for('minimum_vertex_cover')),
    'bipartite-independent':Command(bipartite,lambda g:complement_cover(g)),
    'bipartite-edge-cover':Command(bipartite,methodcaller_for('minimum_edge_cover')),
    'hungarian':Command(lambda d:Assignment(d['matrix']),methodcaller_for('solve'),optional=('maximum',)),
    'blossom':Command(lambda d:GeneralMatching(graph(d)),lambda g:matching_pairs(g.cardinality())),
    'weighted-perfect-matching':g_command(GeneralMatching,'perfect_min_weight'),
    'minimum-edge-cover':g_command(GeneralMatching,'minimum_edge_cover'),
    'dinic':flow_command('dinic'),
    'edmonds-karp':flow_command('edmonds_karp'),
    'ford-fulkerson':flow_command('ford_fulkerson'),
    'min-cost-flow':flow_command('min_cost',('limit',)),
    'edge-connectivity':g_command(GlobalCuts,'edge_connectivity'),
    'vertex-connectivity':g_command(GlobalCuts,'vertex_connectivity'),
    'maximal-matching':g_command(GraphSets,'maximal_matching'),
    'edge-dominating-set':g_command(GraphSets,'maximal_matching'),
    'vertex-cover-2approx':g_command(GraphSets,'vertex_cover'),
    'greedy-independent':Command(lambda d:GraphSets(graph(d)),methodcaller('greedy','independent')),
    'dominating-set-greedy':Command(lambda d:GraphSets(graph(d)),methodcaller('greedy','set-cover')),
    'dominating-set-textbook':Command(lambda d:GraphSets(graph(d)),methodcaller('greedy','remaining-degree')),
    'vertex-coloring':g_command(Coloring,'vertices'),
    'misra-gries':g_command(Coloring,'misra_gries'),
    'dcec':g_command(Coloring,'dcec'),
    'bipartite-edge-coloring':Command(bipartite,methodcaller_for('edge_coloring')),
    'planarity-dmp':g_command(Planarity,'dmp'),
    'planarity-lr':g_command(Planarity,'left_right'),
    'tsp-nearest':Command(small_tsp,methodcaller_for('nearest'),optional=('start','two_opt')),
    'tsp-double-tree':Command(small_tsp,lambda g,start=0:g.christofides(start,True),optional=('start',)),
    'christofides':Command(small_tsp,methodcaller_for('christofides'),optional=('start',)),
    'held-karp':Command(small_tsp,methodcaller_for('held_karp'),optional=('start',)),
    'postman-undirected':Command(lambda d:postman_graph(d,False),methodcaller_for('solve')),
    'postman-directed':Command(lambda d:postman_graph(d,True),methodcaller_for('solve')),
    'postman-mixed':Command(lambda d:MixedPostman(d['n'],d.get('edges',())),methodcaller_for('solve'))
}


def complement_cover(graph):
    cover=graph.minimum_vertex_cover()
    left,right=set(cover['left']),set(cover['right'])
    return {'left':[u for u in range(graph.left) if u not in left],
            'right':[v for v in range(graph.right) if v not in right]}


def matching_pairs(pairs):
    return {'size':len(pairs),'pairs':pairs}


def normalize(value):
    if is_dataclass(value):
        return normalize(asdict(value))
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
    return normalize(command.run(data))


def examples():
    return json.loads(files('graphlib_oj').joinpath('examples.json').read_text(encoding='utf-8'))


def main(argv=None):
    parser=argparse.ArgumentParser(description='NJU graph algorithm library')
    sub=parser.add_subparsers(dest='command',required=True)
    sub.add_parser('list',help='list algorithm IDs')
    solver=sub.add_parser('run',help='run one algorithm with a JSON object')
    solver.add_argument('algorithm',choices=sorted(COMMANDS))
    solver.add_argument('input',nargs='?',default='-',help='UTF-8 JSON path, or - for stdin')
    demo=sub.add_parser('example',help='print a runnable JSON input for the algorithm')
    demo.add_argument('algorithm',choices=sorted(COMMANDS))
    sub.add_parser('check',help='run all bundled example cases and check their expected results')
    args=parser.parse_args(argv)
    try:
        if args.command=='list':
            print('\n'.join(sorted(COMMANDS)))
            return 0
        if args.command=='example':
            print(json.dumps(examples()[args.algorithm]['input'],ensure_ascii=True,indent=2))
            return 0
        if args.command=='check':
            cases=examples()
            if set(cases)!=set(COMMANDS):
                raise ValueError('example coverage differs from the algorithm registry')
            for name,case in cases.items():
                value=run(name,case['input'])
                if value!=case['expected']:
                    print(f'{name}: expected {case["expected"]!r}, got {value!r}',file=sys.stderr)
                    return 1
            print(f'PASS {len(cases)} algorithm examples')
            return 0
        if args.input=='-':
            data=json.load(sys.stdin)
        else:
            data=json.loads(Path(args.input).read_text(encoding='utf-8-sig'))
        print(json.dumps(run(args.algorithm,data),ensure_ascii=True,allow_nan=False))
        return 0
    except (KeyError,ValueError,TypeError,OSError,ImportError) as error:
        print(f'error: {error}',file=sys.stderr)
        return 2
