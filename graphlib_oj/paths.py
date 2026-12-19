from collections import deque
from heapq import heappop,heappush
from math import inf

from .model import Graph,integer,unscale_weight
from .traversal import Traversal


class NegativeCycleError(ValueError):
    """A shortest path query encountered a negative cycle."""


class PathResult:
    def __init__(self,distance,parent,parent_edge):
        self.distance=distance
        self.parent=parent
        self.parent_edge=parent_edge

    def path_to(self,v):
        if type(v) is not int or not 0<=v<len(self.distance):
            raise ValueError('target outside graph')
        if self.distance[v]==inf:
            return None
        vertices=[]
        edges=[]
        while v is not None:
            vertices.append(v)
            if self.parent_edge[v] is not None:
                edges.append(self.parent_edge[v])
            v=self.parent[v]
        return {'vertices':vertices[::-1],'edges':edges[::-1]}


class DaryHeap:
    """Indexed heap. A vertex occurs once, and decrease-key updates its position."""

    def __init__(self,keys,d):
        self.keys=keys
        self.d=integer(d,'heap arity',2)
        self.heap=[]
        self.position={}

    def _swap(self,i,j):
        a,b=self.heap[i],self.heap[j]
        self.heap[i],self.heap[j]=b,a
        self.position[a],self.position[b]=j,i

    def _key(self,u):
        return self.keys[u],u

    def decrease(self,u):
        i=self.position.get(u)
        if i is None:
            i=len(self.heap)
            self.position[u]=i
            self.heap.append(u)
        while i:
            p=(i-1)//self.d
            if self._key(self.heap[p])<=self._key(u):
                break
            self._swap(i,p)
            i=p

    def pop(self):
        root=self.heap[0]
        last=self.heap.pop()
        del self.position[root]
        if self.heap:
            self.heap[0]=last
            self.position[last]=0
            i=0
            while i*self.d+1<len(self.heap):
                first=i*self.d+1
                child=min(range(first,min(first+self.d,len(self.heap))),
                          key=lambda j:self._key(self.heap[j]))
                if self._key(last)<=self._key(self.heap[child]):
                    break
                self._swap(i,child)
                i=child
        return root

    def __bool__(self):
        return bool(self.heap)


class ShortestPaths:
    def __init__(self,graph):
        self.graph=graph

    def _start(self,source):
        self.graph.vertex(source)
        result=PathResult([inf]*self.graph.n,[None]*self.graph.n,[None]*self.graph.n)
        result.distance[source]=0
        return result

    def _integer_graph(self):
        graph,scale=self.graph.integer_weights()
        return self if graph is self.graph else ShortestPaths(graph),scale

    @staticmethod
    def _unscale(result,scale):
        if scale!=1:
            result.distance=[unscale_weight(d,scale) for d in result.distance]
        return result

    @staticmethod
    def _relax(result,u,v,w,eid):
        if result.distance[u]==inf:
            return False
        candidate=result.distance[u]+w
        if candidate<result.distance[v]:
            result.distance[v]=candidate
            result.parent[v]=u
            result.parent_edge[v]=eid
            return True
        return False

    def _heap_dijkstra(self,source,potential=None):
        result=self._start(source)
        dist=result.distance
        queue=[(0,source)]
        while queue:
            d,u=heappop(queue)
            if d!=dist[u]:
                continue
            for v,w,eid in self.graph.neighbors(u):
                if potential is not None:
                    w+=potential[u]-potential[v]
                if self._relax(result,u,v,w,eid):
                    heappush(queue,(dist[v],v))
        return result

    def _dary_dijkstra(self,source,arity,potential=None):
        result=self._start(source)
        heap=DaryHeap(result.distance,arity)
        heap.decrease(source)
        while heap:
            u=heap.pop()
            for v,w,eid in self.graph.neighbors(u):
                if potential is not None:
                    w+=potential[u]-potential[v]
                if self._relax(result,u,v,w,eid):
                    heap.decrease(v)
        return result

    def _dense_dijkstra(self,source):
        g=self.graph
        result=self._start(source)
        seen=[False]*g.n
        for _ in range(g.n):
            u=-1
            for v in range(g.n):
                if not seen[v] and (u<0 or result.distance[v]<result.distance[u]):
                    u=v
            if u<0 or result.distance[u]==inf:
                break
            seen[u]=True
            for v,w,eid in g.neighbors(u):
                self._relax(result,u,v,w,eid)
        return result

    def dijkstra(self,source,mode='heap',arity=None):
        solver,scale=self._integer_graph()
        if solver is not self:
            return self._unscale(solver.dijkstra(source,mode,arity),scale)
        if any(e.weight<0 for e in self.graph.edges):
            raise ValueError('Dijkstra requires nonnegative edge weights')
        if mode=='heap':
            return self._heap_dijkstra(source)
        if mode=='dense':
            return self._dense_dijkstra(source)
        if mode=='dary':
            if arity is None:
                arity=max(2,len(self.graph.edges)//max(1,self.graph.n))
            return self._dary_dijkstra(source,arity)
        raise ValueError('Dijkstra mode must be heap, dense or dary')

    def dense_all_pairs(self,arity=None,*,reweight=False):
        solver,scale=self._integer_graph()
        if solver is not self:
            rows=solver.dense_all_pairs(arity,reweight=reweight)
            return [[unscale_weight(d,scale) for d in row] for row in rows]
        g=self.graph
        if arity is None:
            arity=max(2,len(g.edges)//max(1,g.n))
        integer(arity,'heap arity',2)
        if reweight:
            return self.johnson(arity=arity)
        if any(e.weight<0 for e in g.edges):
            raise ValueError('d-ary Dijkstra requires nonnegative edge weights')
        return [self._dary_dijkstra(u,arity).distance for u in range(g.n)]

    def zero_one(self,source):
        if any(e.weight not in (0,1) for e in self.graph.edges):
            raise ValueError('0-1 BFS requires weights 0 or 1')
        result=self._start(source)
        queue=deque([(0,source)])
        while queue:
            d,u=queue.popleft()
            if d!=result.distance[u]:
                continue
            for v,w,eid in self.graph.neighbors(u):
                if self._relax(result,u,v,int(w),eid):
                    insert=queue.append if w else queue.appendleft
                    insert((result.distance[v],v))
        return result

    def dial(self,source,max_weight=None):
        edges=self.graph.edges
        if any(type(e.weight) is not int or e.weight<0 for e in edges):
            raise ValueError('Dial requires nonnegative integer weights')
        c=max((e.weight for e in edges),default=0)
        if max_weight is not None and integer(max_weight,'max_weight')<c:
            raise ValueError('edge weight exceeds max_weight')
        if c>1_000_000:
            raise ValueError('bucket range too large for Dial; use Dijkstra')
        result=self._start(source)
        buckets=[deque() for _ in range(c+1)]
        buckets[0].append(source)
        waiting=1
        d=0
        while waiting:
            bucket=buckets[d%(c+1)]
            if not bucket:
                d+=1
                continue
            u=bucket.popleft()
            waiting-=1
            if result.distance[u]!=d:
                continue
            for v,w,eid in self.graph.neighbors(u):
                if self._relax(result,u,v,w,eid):
                    buckets[(d+w)%(c+1)].append(v)
                    waiting+=1
        return result

    def _bellman(self,result):
        arcs=list(self.graph.arcs())
        for step in range(self.graph.n):
            changed=False
            for u,v,w,eid in arcs:
                changed=self._relax(result,u,v,w,eid) or changed
            if not changed:
                return result
            if step==self.graph.n-1:
                raise NegativeCycleError('reachable negative cycle')
        return result

    def bellman_ford(self,source):
        solver,scale=self._integer_graph()
        if solver is not self:
            return self._unscale(solver.bellman_ford(source),scale)
        return self._bellman(self._start(source))

    def dag(self,source):
        solver,scale=self._integer_graph()
        if solver is not self:
            return self._unscale(solver.dag(source),scale)
        result=self._start(source)
        for u in Traversal(self.graph).topological():
            for v,w,eid in self.graph.neighbors(u):
                self._relax(result,u,v,w,eid)
        return result

    def floyd_warshall(self):
        solver,scale=self._integer_graph()
        if solver is not self:
            result=solver.floyd_warshall()
            result['distance']=[[unscale_weight(d,scale) for d in row] for row in result['distance']]
            return result
        n=self.graph.n
        distance=[[inf]*n for _ in range(n)]
        nxt=[[None]*n for _ in range(n)]
        for u in range(n):
            distance[u][u]=0
            nxt[u][u]=u
        for u,v,w,_ in self.graph.arcs():
            if w<distance[u][v]:
                distance[u][v]=w
                nxt[u][v]=v
        reachable=[{v for v,d in enumerate(row) if d!=inf} for row in distance]
        for k,row_k in enumerate(distance):
            for u,row_u in enumerate(distance):
                if row_u[k]==inf:
                    continue
                via=row_u[k]
                for v in reachable[k]:
                    alt=via+row_k[v]
                    if alt<row_u[v]:
                        row_u[v]=alt
                        nxt[u][v]=nxt[u][k]
                        reachable[u].add(v)
            if row_k[k]<0:
                raise NegativeCycleError('graph contains a negative cycle')
        if any(distance[u][u]<0 for u in range(n)):
            raise NegativeCycleError('graph contains a negative cycle')
        return {'distance':distance,'next':nxt}

    def floyd_path(self,source,target):
        return self.floyd_paths([(source,target)])[0]

    def floyd_paths(self,queries,method='iterative'):
        if method not in ('iterative','recursive'):
            raise ValueError('path method must be iterative or recursive')
        g=self.graph
        queries=[(g.vertex(s),g.vertex(t)) for s,t in queries]
        if not queries:
            return []
        result=self.floyd_warshall()
        nxt=result['next']

        def append_recursive(u,t,path,remaining):
            if u==t:
                return u
            if not remaining:
                return u
            v=nxt[u][t]
            path.append(v)
            return append_recursive(v,t,path,remaining-1)

        answers=[]
        for s,t in queries:
            path=None
            if nxt[s][t] is not None:
                if method=='recursive':
                    path=[s]
                    u=s
                    while u!=t:
                        u=append_recursive(u,t,path,128)
                else:
                    path=[s]
                    while path[-1]!=t:
                        path.append(nxt[path[-1]][t])
            answers.append({'distance':result['distance'][s][t],'vertices':path})
        return answers

    def min_plus(self):
        solver,scale=self._integer_graph()
        if solver is not self:
            return [[unscale_weight(d,scale) for d in row] for row in solver.min_plus()]
        n=self.graph.n
        distance=[[0 if u==v else inf for v in range(n)] for u in range(n)]
        for u,v,w,_ in self.graph.arcs():
            distance[u][v]=min(distance[u][v],w)
        limit=1
        # With zero diagonal, squaring doubles the allowed number of edges.
        while limit<n:
            new=[[inf]*n for _ in range(n)]
            for u,row in enumerate(distance):
                for k,d in enumerate(row):
                    if d==inf:
                        continue
                    for v,w in enumerate(distance[k]):
                        if w!=inf:
                            new[u][v]=min(new[u][v],d+w)
            distance=new
            limit*=2
        if any(distance[u][u]<0 for u in range(n)):
            raise NegativeCycleError('graph contains a negative cycle')
        return distance

    def johnson(self,*,arity=None):
        solver,scale=self._integer_graph()
        if solver is not self:
            return [[unscale_weight(d,scale) for d in row] for row in solver.johnson(arity=arity)]
        if arity is not None:
            integer(arity,'heap arity',2)
        n=self.graph.n
        h=self._bellman(PathResult([0]*n,[None]*n,[None]*n)).distance
        distance=[]
        for u in range(n):
            if arity is None:
                row=self._heap_dijkstra(u,potential=h).distance
            else:
                row=self._dary_dijkstra(u,arity,potential=h).distance
            distance.append([d-h[u]+h[v] if d!=inf else inf for v,d in enumerate(row)])
        return distance


class DifferenceConstraints:
    """Solve x[v] - x[u] <= bound over all constraints."""

    def __init__(self,n,constraints=()):
        self.graph=Graph(n,((u,v,bound) for u,v,bound in constraints),directed=True)

    def solve(self):
        n=self.graph.n
        result=PathResult([0]*n,[None]*n,[None]*n)
        solver,scale=ShortestPaths(self.graph)._integer_graph()
        try:
            return ShortestPaths._unscale(solver._bellman(result),scale).distance
        except NegativeCycleError:
            return None
