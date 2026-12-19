from math import inf,isfinite


def integer(value,name,minimum=0):
    if type(value) is not int or value<minimum:
        raise ValueError(f'{name} must be an integer >= {minimum}')
    return value


def weight(value):
    if type(value) not in (int,float) or (isinstance(value,float) and not isfinite(value)):
        raise ValueError('edge weight must be a finite number')
    return value


def integer_weights(weights):
    """Scale finite binary floating-point weights to integers without rounding."""
    ratios=[w.as_integer_ratio() for w in weights]
    scale=max((b for _,b in ratios),default=1)
    return [a*(scale//b) for a,b in ratios],scale


def unscale_weight(value,scale):
    if scale==1 or value==inf:
        return value
    try:
        return value/scale
    except OverflowError:
        quotient,remainder=divmod(value,scale)
        if not remainder:
            return quotient
        raise ValueError('finite nonintegral result exceeds floating-point range') from None


class Edge:
    def __init__(self,id,u,v,weight=1):
        self._id=id
        self._u=u
        self._v=v
        self._weight=weight

    @property
    def id(self):
        return self._id

    @property
    def u(self):
        return self._u

    @property
    def v(self):
        return self._v

    @property
    def weight(self):
        return self._weight


class Graph:
    """Fixed vertex set, adjacency lists, stable IDs for loops and parallel edges."""

    def __init__(self,n,edges=(),*,directed=False):
        self._n=integer(n,'n')
        if type(directed) is not bool:
            raise ValueError('directed must be a boolean')
        self._directed=directed
        self._edges=[]
        self._adj=[[] for _ in range(n)]
        for edge in edges:
            self.add_edge(*edge)

    @property
    def n(self):
        return self._n

    @property
    def directed(self):
        return self._directed

    @property
    def edges(self):
        return tuple(self._edges)

    def vertex(self,v):
        if type(v) is not int or not 0<=v<self.n:
            raise ValueError(f'vertex {v!r} is outside [0, {self.n})')
        return v

    def add_edge(self,u,v,w=1):
        self.vertex(u)
        self.vertex(v)
        edge=Edge(len(self._edges),u,v,weight(w))
        self._edges.append(edge)
        self._adj[u].append((v,edge.weight,edge.id))
        if not self.directed:
            self._adj[v].append((u,edge.weight,edge.id))
        return edge.id

    def neighbors(self,u):
        return iter(self._adj[self.vertex(u)])

    def degree(self,u):
        return len(self._adj[self.vertex(u)])

    def arcs(self):
        for u,row in enumerate(self._adj):
            for v,w,eid in row:
                yield u,v,w,eid

    def integer_weights(self):
        """Return an integral-weight graph with the same edge IDs, and its scale."""
        if not any(type(e.weight) is float for e in self._edges):
            return self,1
        weights,scale=integer_weights(e.weight for e in self._edges)
        return Graph(self.n,((e.u,e.v,w) for e,w in zip(self._edges,weights)),
                     directed=self.directed),scale

    def require(self,directed):
        if self.directed!=directed:
            raise ValueError('requires a directed graph' if directed else 'requires an undirected graph')

    def transpose(self):
        if not self.directed:
            return Graph(self.n,((e.u,e.v,e.weight) for e in self._edges))
        return Graph(self.n,((e.v,e.u,e.weight) for e in self._edges),directed=True)

    def induced(self,vertices):
        """Return a subgraph and the original IDs in new vertex order."""
        original=list(dict.fromkeys(self.vertex(u) for u in vertices))
        index={u:i for i,u in enumerate(original)}
        return Graph(len(original),((index[e.u],index[e.v],e.weight) for e in self._edges
                                     if e.u in index and e.v in index),directed=self.directed),original

    def simple_edge_set(self,*,strict=False):
        pairs=set()
        for e in self._edges:
            pair=(e.u,e.v) if self.directed else tuple(sorted((e.u,e.v)))
            if e.u==e.v or pair in pairs:
                if strict:
                    raise ValueError('requires a simple graph without loops or parallel edges')
            else:
                pairs.add(pair)
        return pairs

    def complement(self):
        pairs=self.simple_edge_set()
        return Graph(self.n,((u,v) for u in range(self.n)
                             for v in range(0 if self.directed else u+1,self.n)
                             if u!=v and (u,v) not in pairs),directed=self.directed)

    def combine(self,other,operation):
        if other.n!=self.n or other.directed!=self.directed:
            raise ValueError('graphs must have the same vertex set and directedness')
        a,b=self.simple_edge_set(),other.simple_edge_set()
        operations={'union':a.union,'intersection':a.intersection,'difference':a.difference,
                    'symmetric-difference':a.symmetric_difference}
        if operation not in operations:
            raise ValueError('unknown graph operation')
        return Graph(self.n,sorted(operations[operation](b)),directed=self.directed)


class GraphPair:
    """Two simple undirected graphs with lazy complements and edge counters."""

    def __init__(self,n):
        self._graph=Graph(n)
        self._pairs=[set(),set()]
        self._complemented=[False,False]
        self._intersection=0
        self._universe=n*(n-1)//2

    def toggle(self,side,u,v):
        integer(side,'side')
        if side>1 or self._graph.vertex(u)==self._graph.vertex(v):
            raise ValueError('side must be 0 or 1 and endpoints must differ')
        pair=tuple(sorted((u,v)))
        edges=self._pairs[side]
        common=pair in self._pairs[1-side]
        if pair in edges:
            edges.remove(pair)
            self._intersection-=common
        else:
            edges.add(pair)
            self._intersection+=common

    def complement(self,side):
        if type(side) is not int or side not in (0,1):
            raise ValueError('side must be 0 or 1')
        self._complemented[side]=not self._complemented[side]

    def counts(self):
        a,b=map(len,self._pairs)
        c=self._intersection
        flags=self._complemented
        intersection={(False,False):c,(True,False):b-c,(False,True):a-c,
                      (True,True):self._universe-a-b+c}[tuple(flags)]
        sizes=[self._universe-size if flip else size for size,flip in zip((a,b),flags)]
        return {'edges':sizes,'intersection':intersection,'union':sum(sizes)-intersection}


class DisjointSet:
    def __init__(self,n):
        self.parent=list(range(n))
        self.size=[1]*n
        self.count=n

    def find(self,u):
        while u!=self.parent[u]:
            self.parent[u]=self.parent[self.parent[u]]
            u=self.parent[u]
        return u

    def union(self,u,v):
        u,v=self.find(u),self.find(v)
        if u==v:
            return False
        if self.size[u]<self.size[v]:
            u,v=v,u
        self.parent[v]=u
        self.size[u]+=self.size[v]
        self.count-=1
        return True
