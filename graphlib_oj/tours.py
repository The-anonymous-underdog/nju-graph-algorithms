from math import inf

from .flow import FlowNetwork
from .matching import GeneralMatching
from .model import Graph,integer_weights,unscale_weight,weight
from .paths import ShortestPaths
from .traversal import Connectivity


class Walk:
    def __init__(self,vertices,edges,weight):
        self.vertices=vertices
        self.edges=edges
        self.weight=weight


class Euler:
    def __init__(self,graph):
        self.graph=graph

    def walk(self,start=None,circuit=False):
        g=self.graph
        graph,scale=g.integer_weights()
        if graph is not g:
            result=Euler(graph).walk(start,circuit)
            if result is not None:
                result.weight=unscale_weight(result.weight,scale)
            return result
        edges=g.edges
        if start is not None:
            g.vertex(start)
        if not edges:
            return Walk([0 if start is None else start] if g.n else [],[],0)
        active={u for e in edges for u in (e.u,e.v)}
        if g.directed:
            balance=[0]*g.n
            for e in edges:
                balance[e.u]+=1
                balance[e.v]-=1
            plus=[u for u,b in enumerate(balance) if b==1]
            minus=[u for u,b in enumerate(balance) if b==-1]
            if any(abs(b)>1 for b in balance) or len(plus)>1 or (circuit and plus):
                return None
            endpoints=plus if plus and minus else []
        else:
            endpoints=[u for u in sorted(active) if g.degree(u)%2]
            if len(endpoints)>2 or (circuit and endpoints):
                return None
        allowed=set(endpoints) if endpoints else active
        if start is None:
            start=min(allowed)
        elif start not in allowed:
            return None
        adjacent={}
        for u in active:
            adjacent[u]=g.neighbors(u)
        used=set()
        stack=[(start,None)]
        vertices=[]
        route=[]
        while stack:
            u,eid=stack[-1]
            for v,_,i in adjacent[u]:
                if i not in used:
                    used.add(i)
                    stack.append((v,i))
                    break
            else:
                vertices.append(u)
                if eid is not None:
                    route.append(eid)
                stack.pop()
        if len(used)!=len(edges):
            return None
        return Walk(vertices[::-1],route[::-1],sum(e.weight for e in edges))


class TravelingSalesman:
    def __init__(self,matrix):
        self.d=[list(row) for row in matrix]
        self.n=len(self.d)
        if any(len(row)!=self.n for row in self.d):
            raise ValueError('TSP requires a square distance matrix')
        self.symmetric=True
        for u,row in enumerate(self.d):
            for v,w in enumerate(row):
                if weight(w)<0 or (u==v and w!=0):
                    raise ValueError('TSP distances must be nonnegative and zero on the diagonal')
                if w!=self.d[v][u]:
                    self.symmetric=False

    def _start(self,start):
        if type(start) is not int or not 0<=start<max(1,self.n):
            raise ValueError('start outside distance matrix')

    def _tour(self,vertices):
        return {'tour':vertices,'weight':sum(self.d[u][v] for u,v in zip(vertices,vertices[1:]))}

    def _integer_matrix(self):
        if not any(type(w) is float for row in self.d for w in row):
            return self,1
        weights,scale=integer_weights(w for row in self.d for w in row)
        matrix=[weights[u*self.n:(u+1)*self.n] for u in range(self.n)]
        return TravelingSalesman(matrix),scale

    def nearest(self,start=0,two_opt=False):
        solver,scale=self._integer_matrix()
        if solver is not self:
            result=solver.nearest(start,two_opt)
            result['weight']=unscale_weight(result['weight'],scale)
            return result
        self._start(start)
        if two_opt and not self.symmetric:
            raise ValueError('2-opt requires a symmetric distance matrix')
        if not self.n:
            return self._tour([])
        left=set(range(self.n))-{start}
        tour=[start]
        while left:
            u=tour[-1]
            v=min(left,key=lambda v:(self.d[u][v],v))
            left.remove(v)
            tour.append(v)
        tour.append(start)
        if two_opt:
            while True:
                change=None
                for i in range(1,self.n):
                    a,b=tour[i-1:i+1]
                    for j in range(i+1,self.n):
                        c,e=tour[j:j+2]
                        if self.d[a][c]+self.d[b][e]<self.d[a][b]+self.d[c][e]:
                            change=(i,j)
                            break
                    if change is not None:
                        break
                if change is None:
                    break
                i,j=change
                tour[i:j+1]=reversed(tour[i:j+1])
        return self._tour(tour)

    def held_karp(self,start=0):
        solver,scale=self._integer_matrix()
        if solver is not self:
            result=solver.held_karp(start)
            result['weight']=unscale_weight(result['weight'],scale)
            return result
        self._start(start)
        if self.n>18:
            raise ValueError('Held-Karp is limited to 18 vertices')
        if not self.n:
            return self._tour([])

        memo={}

        def best(u,mask):
            if not mask:
                return self.d[u][start]
            key=(u,mask)
            if key not in memo:
                cost=inf
                for v in range(self.n):
                    if mask&(1<<v):
                        cost=min(cost,self.d[u][v]+best(v,mask^(1<<v)))
                memo[key]=cost
            return memo[key]

        mask=((1<<self.n)-1)^(1<<start)
        u=start
        tour=[start]
        while mask:
            v=min((v for v in range(self.n) if mask>>v&1),
                  key=lambda v:(self.d[u][v]+best(v,mask^(1<<v)),v))
            tour.append(v)
            mask^=1<<v
            u=v
        return self._tour(tour+[start])

    def _metric(self):
        if not self.symmetric:
            raise ValueError('metric TSP requires a symmetric distance matrix')
        for row_u in self.d:
            for k,row_k in enumerate(self.d):
                for v,direct in enumerate(row_u):
                    via=row_u[k]+row_k[v]
                    tolerance=1e-12*max(direct,via) if isinstance(direct,float) or isinstance(via,float) else 0
                    if direct>via+tolerance:
                        raise ValueError('approximation guarantee requires the triangle inequality')

    def christofides(self,start=0,double_tree=False):
        self._start(start)
        self._metric()
        solver,scale=self._integer_matrix()
        result=solver._christofides(start,double_tree)
        result['weight']=unscale_weight(result['weight'],scale)
        return result

    def _christofides(self,start,double_tree):
        if self.n<2:
            return self.nearest(start)
        # Dense Prim on the complete metric graph, without materializing its edge list.
        pending=set(range(self.n))-{start}
        parent=[start]*self.n
        tree=Graph(self.n)
        while pending:
            v=min(pending,key=lambda v:(self.d[parent[v]][v],v))
            pending.remove(v)
            u=parent[v]
            tree.add_edge(u,v,self.d[u][v])
            if double_tree:
                tree.add_edge(u,v,self.d[u][v])
            for z in pending:
                if self.d[v][z]<self.d[parent[z]][z]:
                    parent[z]=v
        if not double_tree:
            odd=[u for u in range(self.n) if tree.degree(u)%2]
            matching=Graph(len(odd),((i,j,self.d[u][odd[j]]) for i,u in enumerate(odd)
                                      for j in range(i+1,len(odd))))
            for i,j in GeneralMatching(matching).perfect_min_weight()['pairs']:
                u,v=odd[i],odd[j]
                tree.add_edge(u,v,self.d[u][v])
        tour=list(dict.fromkeys(Euler(tree).walk(start,True).vertices))
        return self._tour(tour+[start])


class Postman:
    def __init__(self,graph):
        self.graph=graph
        if any(e.weight<0 for e in graph.edges):
            raise ValueError('postman requires nonnegative weights')

    def _route(self,extra):
        g=self.graph
        edges=g.edges
        original=[e.id for e in edges]+list(extra)
        copy=Graph(g.n,((edges[i].u,edges[i].v,edges[i].weight) for i in original),
                   directed=g.directed)
        result=Euler(copy).walk(circuit=True)
        if result is None:
            raise ValueError('postman graph admits no closed route')
        return Walk(result.vertices,[original[i] for i in result.edges],result.weight)

    def solve(self):
        g=self.graph
        if not g.directed:
            graph,scale=g.integer_weights()
            if graph is not g:
                result=Postman(graph).solve()
                result.weight=unscale_weight(result.weight,scale)
                return result
        edges=g.edges
        if not edges:
            return self._route([])
        vertices={u for e in edges for u in (e.u,e.v)}
        groups=Connectivity(g).scc() if g.directed else Connectivity(g).components()
        if not any(vertices.issubset(group) for group in groups):
            raise ValueError('all nonisolated vertices must be connected (strongly if directed)')
        return self._directed(vertices) if g.directed else self._undirected(vertices)

    def _undirected(self,vertices):
        g=self.graph
        odd=sorted(u for u in vertices if g.degree(u)%2)
        solver=ShortestPaths(g)
        paths=[solver.dijkstra(u) for u in odd]
        metric=Graph(len(odd),((i,j,paths[i].distance[v]) for j,v in enumerate(odd)
                              for i in range(j)))
        pairs=GeneralMatching(metric).perfect_min_weight()['pairs']
        return self._route(eid for i,j in pairs for eid in paths[i].path_to(odd[j])['edges'])

    def _directed(self,vertices):
        g=self.graph
        edges=g.edges
        if any(type(e.weight) is not int for e in edges):
            raise ValueError('directed postman requires integer weights')
        balance=[0]*g.n
        for e in edges:
            balance[e.u]-=1
            balance[e.v]+=1
        demand=sum(b for b in balance if b>0)
        if not demand:
            return self._route([])
        s,t=g.n,g.n+1
        net=FlowNetwork(g.n+2)
        for e in edges:
            net.add_edge(e.u,e.v,demand,e.weight)
        for u in sorted(vertices):
            if balance[u]>0:
                net.add_edge(s,u,balance[u])
            if balance[u]<0:
                net.add_edge(u,t,-balance[u])
        result=net.min_cost(s,t,demand)
        if result.value!=demand:
            raise ValueError('postman graph cannot be balanced')
        return self._route(eid for eid,f in enumerate(result.edge_flow[:len(edges)]) for _ in range(f))


class MixedPostman:
    """Exact solver for small mixed instances by required-edge orientation enumeration."""

    def __init__(self,n,edges):
        self.n=n
        self.edges=[]
        validator=Graph(n,directed=True)
        for u,v,w,directed in edges:
            if type(directed) is not bool or type(w) is not int or w<0:
                raise ValueError('mixed edges require nonnegative integer weight and boolean directedness')
            validator.add_edge(u,v,w)
            self.edges.append((u,v,w,directed))

    def solve(self):
        n,edges=self.n,self.edges
        flexible=[i for i,(u,v,_,d) in enumerate(edges) if not d and u!=v]
        if len(flexible)>14:
            raise ValueError('exact mixed postman is limited to 14 nonloop undirected edges')
        # Any feasible route chooses one required traversal of each edge. Fixing
        # those directions leaves unlimited extra traversals in their legal directions.
        position={eid:i for i,eid in enumerate(flexible)}
        base_weight=sum(e[2] for e in edges)
        best=None
        s,t=n,n+1
        travel=[(u,v,w,i) for i,(u,v,w,_) in enumerate(edges)]
        travel.extend((v,u,w,i) for i,(u,v,w,d) in enumerate(edges) if not d and u!=v)
        for mask in range(1<<len(flexible)):
            copy=Graph(n,directed=True)
            balance=[0]*n
            original=[]
            for i,(u,v,w,_) in enumerate(edges):
                if i in position and mask>>position[i]&1:
                    u,v=v,u
                copy.add_edge(u,v,w)
                original.append(i)
                balance[u]-=1
                balance[v]+=1
            total=sum(b for b in balance if b>0)
            if total:
                net=FlowNetwork(n+2)
                for u,v,w,_ in travel:
                    net.add_edge(u,v,total,w)
                for u,b in enumerate(balance):
                    if b>0:
                        net.add_edge(s,u,b)
                    if b<0:
                        net.add_edge(u,t,-b)
                result=net.min_cost(s,t,total)
                if result.value!=total or (best is not None and base_weight+result.cost>=best.weight):
                    continue
                for (u,v,w,eid),copies in zip(travel,result.edge_flow):
                    for _ in range(copies):
                        copy.add_edge(u,v,w)
                        original.append(eid)
            walk=Euler(copy).walk(circuit=True)
            if walk is not None and (best is None or walk.weight<best.weight):
                best=Walk(walk.vertices,[original[i] for i in walk.edges],walk.weight)
        return best
