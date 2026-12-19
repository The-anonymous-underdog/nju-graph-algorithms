from collections import deque
from heapq import heappop,heappush
from math import inf

from .model import Graph,integer
from .traversal import Connectivity,Traversal


class ResidualArc:
    def __init__(self,to,reverse,capacity,cost=0):
        self.to=to
        self.reverse=reverse
        self.capacity=capacity
        self.cost=cost


class FlowResult:
    def __init__(self,value,edge_flow,source_side,cost=0):
        self.value=value
        self.edge_flow=edge_flow
        self.source_side=source_side
        self.cost=cost


class FlowNetwork:
    """Immutable arc definitions between runs. A solver builds fresh residual state."""

    def __init__(self,n):
        self.n=integer(n,'n')
        self._edges=[]

    def _vertex(self,u):
        if type(u) is not int or not 0<=u<self.n:
            raise ValueError('flow endpoint outside graph')
        return u

    def add_edge(self,u,v,capacity,cost=0):
        self._vertex(u)
        self._vertex(v)
        integer(capacity,'capacity')
        if type(cost) is not int:
            raise ValueError('cost must be an integer')
        self._edges.append((u,v,capacity,cost))
        return len(self._edges)-1

    def _residual(self,s,t):
        self._vertex(s)
        self._vertex(t)
        if s==t:
            raise ValueError('source and sink must differ')
        adj=[[] for _ in range(self.n)]
        forward=[]
        for u,v,c,w in self._edges:
            f=ResidualArc(v,len(adj[v])+(u==v),c,w)
            r=ResidualArc(u,len(adj[u]),0,-w)
            adj[u].append(f)
            adj[v].append(r)
            forward.append(f)
        return adj,forward

    @staticmethod
    def _levels(adj,s):
        levels=[-1]*len(adj)
        levels[s]=0
        queue=deque([s])
        while queue:
            u=queue.popleft()
            for e in adj[u]:
                if e.capacity and levels[e.to]<0:
                    levels[e.to]=levels[u]+1
                    queue.append(e.to)
        return levels

    def _result(self,adj,forward,s,value,cost=0):
        return FlowResult(value,[old[2]-arc.capacity for old,arc in zip(self._edges,forward)],
                          [u for u,d in enumerate(self._levels(adj,s)) if d>=0],cost)

    def dinic(self,s,t):
        adj,forward=self._residual(s,t)
        value=0
        while True:
            levels=self._levels(adj,s)
            if levels[t]<0:
                return self._result(adj,forward,s,value)
            cursor=[0]*self.n
            vertices=[s]
            path=[]
            while vertices:
                u=vertices[-1]
                if u==t:
                    amount=min(e.capacity for e in path)
                    for e in path:
                        e.capacity-=amount
                        adj[e.to][e.reverse].capacity+=amount
                    value+=amount
                    # Resume before the first saturated edge on the path.
                    first=next(i for i,e in enumerate(path) if not e.capacity)
                    del path[first:]
                    del vertices[first+1:]
                    continue
                while cursor[u]<len(adj[u]):
                    e=adj[u][cursor[u]]
                    if e.capacity and levels[e.to]==levels[u]+1:
                        path.append(e)
                        vertices.append(e.to)
                        break
                    cursor[u]+=1
                else:
                    vertices.pop()
                    if path:
                        path.pop()
                        cursor[vertices[-1]]+=1

    def augmenting_paths(self,s,t,method='bfs'):
        if method not in ('bfs','dfs'):
            raise ValueError('augmenting path method must be bfs or dfs')
        adj,forward=self._residual(s,t)
        value=0
        while True:
            parent=[None]*self.n
            parent[s]=(s,None)
            queue=deque([s])
            while queue and parent[t] is None:
                u=queue.popleft() if method=='bfs' else queue.pop()
                for e in adj[u]:
                    if e.capacity and parent[e.to] is None:
                        parent[e.to]=(u,e)
                        queue.append(e.to)
            if parent[t] is None:
                return self._result(adj,forward,s,value)
            value+=self._augment(adj,parent,s,t,inf)[0]

    def edmonds_karp(self,s,t):
        return self.augmenting_paths(s,t)

    def ford_fulkerson(self,s,t):
        return self.augmenting_paths(s,t,'dfs')

    @staticmethod
    def _augment(adj,parent,s,t,limit):
        v=t
        path=[]
        while v!=s:
            v,e=parent[v]
            path.append(e)
        amount=min(limit,min(e.capacity for e in path))
        for e in path:
            e.capacity-=amount
            adj[e.to][e.reverse].capacity+=amount
        return amount,amount*sum(e.cost for e in path)

    def min_cost(self,s,t,limit=None,*,cycle_scope='global'):
        if type(limit) is int and limit==-1:
            limit=None
        if limit is not None:
            integer(limit,'limit')
        if cycle_scope not in ('global','reachable','reject'):
            raise ValueError('cycle_scope must be global, reachable or reject')
        adj,forward=self._residual(s,t)
        potential=[0]*self.n
        value=cost=0
        if any(c and w<0 for _,_,c,w in self._edges):
            potential,cost=self._initial_cost(adj,s,cycle_scope)
        while limit is None or value<limit:
            d=[inf]*self.n
            d[s]=0
            parent=[None]*self.n
            queue=[(0,s)]
            while queue:
                dist,u=heappop(queue)
                if dist!=d[u]:
                    continue
                for e in adj[u]:
                    alt=dist+e.cost+potential[u]-potential[e.to]
                    if e.capacity and alt<d[e.to]:
                        d[e.to]=alt
                        parent[e.to]=(u,e)
                        heappush(queue,(alt,e.to))
            if parent[t] is None:
                break
            for u in range(self.n):
                if d[u]!=inf:
                    potential[u]+=d[u]
            amount,extra=self._augment(adj,parent,s,t,inf if limit is None else limit-value)
            value+=amount
            cost+=extra
        return self._result(adj,forward,s,value,cost)

    def _initial_cost(self,adj,s,scope):
        cost=0
        while True:
            distance=[inf if scope=='reachable' else 0]*self.n
            distance[s]=0
            parent=[None]*self.n
            for _ in range(self.n):
                changed=None
                for u,row in enumerate(adj):
                    if distance[u]==inf:
                        continue
                    for e in row:
                        if e.capacity and distance[u]+e.cost<distance[e.to]:
                            distance[e.to]=distance[u]+e.cost
                            parent[e.to]=(u,e)
                            changed=e.to
                if changed is None:
                    return [0 if d==inf else d for d in distance],cost
            if scope!='global':
                raise ValueError('min-cost flow input contains a negative-cost cycle')

            # A change on pass n leads into a negative residual cycle. Sending
            # flow along it lowers the cost without changing any net balance.
            v=changed
            for _ in range(self.n):
                v=parent[v][0]
            start=v
            cycle=[]
            while True:
                v,e=parent[v]
                cycle.append(e)
                if v==start:
                    break
            amount=min(e.capacity for e in cycle)
            for e in cycle:
                e.capacity-=amount
                adj[e.to][e.reverse].capacity+=amount
            cost+=amount*sum(e.cost for e in cycle)


class GlobalCuts:
    def __init__(self,graph):
        graph.require(False)
        self.graph=graph

    def edge_connectivity(self):
        g=self.graph
        if g.n<2:
            return 0
        # Alongside connectivity, detect cuts of size one using the original edge IDs.
        if len(Traversal(g).components())>1:
            return 0
        if Connectivity(g).lowlink().bridges:
            return 1
        matrix=[[0]*g.n for _ in range(g.n)]
        for e in g.edges:
            if e.u!=e.v:
                matrix[e.u][e.v]+=1
                matrix[e.v][e.u]+=1
        active=list(range(g.n))
        answer=inf
        while len(active)>1:
            score=[0]*g.n
            seen=set()
            last=None
            for _ in range(len(active)):
                u=max((v for v in active if v not in seen),key=lambda v:score[v])
                if len(seen)==len(active)-1:
                    answer=min(answer,score[u])
                    if not answer:
                        return 0
                    for v in active:
                        if v not in (u,last):
                            matrix[last][v]+=matrix[u][v]
                            matrix[v][last]=matrix[last][v]
                    active.remove(u)
                    break
                seen.add(u)
                last=u
                for v in active:
                    score[v]+=matrix[u][v]
        return answer

    def vertex_connectivity(self):
        g=self.graph
        n=g.n
        if n<2 or len(Traversal(g).components())>1:
            return 0
        pairs=g.simple_edge_set()
        if Connectivity(g).lowlink().articulation:
            return 1
        best=min(len({v for v,_,_ in g.neighbors(u) if v!=u}) for u in range(n))
        net=FlowNetwork(2*n)
        for u in range(n):
            net.add_edge(2*u,2*u+1,1)
        for u,v in sorted(pairs):
            net.add_edge(2*u+1,2*v,n)
            net.add_edge(2*v+1,2*u,n)
        for s in range(n):
            for t in range(s+1,n):
                if (s,t) in pairs:
                    continue
                best=min(best,net.dinic(2*s+1,2*t).value)
                if best==2:
                    return 2
        return best
