from collections import deque
from heapq import heappop,heappush
from math import inf

from .model import Graph,integer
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
                    reduced=w+potential[u]-potential[v]
                    # Roundoff can make a mathematically zero reduced cost slightly negative.
                    w=max(0,reduced)
                if self._relax(result,u,v,w,eid):
                    heappush(queue,(dist[v],v))
        return result

    def _dary_dijkstra(self,source,arity):
        result=self._start(source)
        heap=DaryHeap(result.distance,arity)
        heap.decrease(source)
        while heap:
            u=heap.pop()
            for v,w,eid in self.graph.neighbors(u):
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

    def dense_all_pairs(self,arity=None):
        g=self.graph
        if any(e.weight<0 for e in g.edges):
            raise ValueError('d-ary Dijkstra requires nonnegative edge weights')
        if arity is None:
            arity=max(2,len(g.edges)//max(1,g.n))
        integer(arity,'heap arity',2)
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
                if self._relax(result,u,v,w,eid):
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
        return self._bellman(self._start(source))

    def dag(self,source):
        result=self._start(source)
        for u in Traversal(self.graph).topological():
            for v,w,eid in self.graph.neighbors(u):
                self._relax(result,u,v,w,eid)
        return result

    def floyd_warshall(self):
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
        for k,row_k in enumerate(distance):
            for u,row_u in enumerate(distance):
                if row_u[k]==inf:
                    continue
                via=row_u[k]
                for v,tail in enumerate(row_k):
                    if tail==inf:
                        continue
                    alt=via+tail
                    if alt<row_u[v]:
                        row_u[v]=alt
                        nxt[u][v]=nxt[u][k]
        if any(distance[u][u]<0 for u in range(n)):
            raise NegativeCycleError('graph contains a negative cycle')
        return {'distance':distance,'next':nxt}

    def floyd_path(self,source,target):
        g=self.graph
        g.vertex(source)
        g.vertex(target)
        result=self.floyd_warshall()
        nxt=result['next']
        if nxt[source][target] is None:
            return {'distance':inf,'vertices':None}
        path=[source]
        while path[-1]!=target:
            path.append(nxt[path[-1]][target])
        return {'distance':result['distance'][source][target],'vertices':path}

    def min_plus(self):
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

    def johnson(self):
        n=self.graph.n
        h=self._bellman(PathResult([0]*n,[None]*n,[None]*n)).distance
        distance=[]
        for u in range(n):
            row=self._heap_dijkstra(u,potential=h).distance
            distance.append([d-h[u]+h[v] if d!=inf else inf for v,d in enumerate(row)])
        return distance


class DifferenceConstraints:
    """Solve x[v] - x[u] <= bound over all constraints."""

    def __init__(self,n,constraints=()):
        self.graph=Graph(n,constraints,directed=True)

    def solve(self):
        n=self.graph.n
        result=PathResult([0]*n,[None]*n,[None]*n)
        try:
            return ShortestPaths(self.graph)._bellman(result).distance
        except NegativeCycleError:
            return None
