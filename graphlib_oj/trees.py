from heapq import heappop,heappush

from .model import DisjointSet,Graph,unscale_weight


class Forest:
    def __init__(self,weight,edges,components):
        self.weight=weight
        self.edges=edges
        self.components=components


class SpanningTrees:
    def __init__(self,graph):
        graph.require(False)
        self.graph=graph

    def kruskal(self,maximum=False,buckets=False):
        g=self.graph
        if not buckets:
            scaled,scale=g.integer_weights()
            if scaled is not g:
                result=SpanningTrees(scaled).kruskal(maximum)
                result.weight=unscale_weight(result.weight,scale)
                return result
        edges=g.edges
        if buckets:
            if any(type(e.weight) is not int or not 0<=e.weight<=1_000_000 for e in edges):
                raise ValueError('bucket Kruskal requires small nonnegative integer weights')
            rows=[[] for _ in range(1+max((e.weight for e in edges),default=0))]
            for e in edges:
                rows[e.weight].append(e)
            ordered=(e for row in (reversed(rows) if maximum else rows) for e in row)
        else:
            ordered=sorted(edges,key=lambda e:((-e.weight if maximum else e.weight),e.id))
        sets=DisjointSet(g.n)
        result=Forest(0,[],g.n)
        for e in ordered:
            if sets.union(e.u,e.v):
                result.weight+=e.weight
                result.edges.append(e.id)
                if sets.count==1:
                    break
        result.components=sets.count
        return result

    def prim(self,maximum=False,dense=False,*,matrix=False):
        graph,scale=self.graph.integer_weights()
        if graph is not self.graph:
            result=SpanningTrees(graph).prim(maximum,dense,matrix=matrix)
            result.weight=unscale_weight(result.weight,scale)
            return result
        if matrix:
            return self._dense_prim(maximum,matrix=True)
        if dense:
            return self._dense_prim(maximum)
        g=self.graph
        sign=-1 if maximum else 1
        seen=[False]*g.n
        answer=Forest(0,[],0)
        for root in range(g.n):
            if seen[root]:
                continue
            answer.components+=1
            queue=[(0,-1,root)]
            while queue:
                w,eid,u=heappop(queue)
                if seen[u]:
                    continue
                seen[u]=True
                if eid>=0:
                    answer.weight+=w*sign
                    answer.edges.append(eid)
                for v,cost,edge_id in g.neighbors(u):
                    if not seen[v]:
                        heappush(queue,(sign*cost,edge_id,v))
        return answer

    def _dense_prim(self,maximum,matrix=False):
        g=self.graph
        sign=-1 if maximum else 1
        rows=None
        if matrix:
            rows=[[None]*g.n for _ in range(g.n)]
            for e in g.edges:
                candidate=(sign*e.weight,e.id)
                old=rows[e.u][e.v]
                if old is None or candidate<old:
                    rows[e.u][e.v]=rows[e.v][e.u]=candidate
        answer=Forest(0,[],0)
        seen=[False]*g.n
        best=[None]*g.n
        for root in range(g.n):
            if seen[root]:
                continue
            answer.components+=1
            best[root]=(0,-1)
            while True:
                u=-1
                for v in range(g.n):
                    if not seen[v] and best[v] is not None and (u<0 or best[v]<best[u]):
                        u=v
                if u<0:
                    break
                seen[u]=True
                w,eid=best[u]
                if eid>=0:
                    answer.weight+=sign*w
                    answer.edges.append(eid)
                if rows is None:
                    candidates=((v,(sign*cost,eid)) for v,cost,eid in g.neighbors(u))
                else:
                    candidates=enumerate(rows[u])
                for v,candidate in candidates:
                    if candidate is not None and not seen[v] and (best[v] is None or candidate<best[v]):
                        best[v]=candidate
        return answer

    def second(self,strict=False):
        g=self.graph
        scaled,scale=g.integer_weights()
        if scaled is not g:
            result=SpanningTrees(scaled).second(strict)
            return {key:unscale_weight(w,scale) if w is not None else None for key,w in result.items()}
        mst=self.kruskal()
        if mst.components>1:
            raise ValueError('second tree requires a connected graph')
        edges=g.edges
        used=set(mst.edges)
        tree=Graph(g.n,((edges[i].u,edges[i].v,edges[i].weight) for i in mst.edges))
        index=TreeIndex(tree)
        best=None
        for e in edges:
            if e.id in used or e.u==e.v:
                continue
            top=index.largest(e.u,e.v)
            remove=next((w for w in top if not strict or w<e.weight),None)
            if remove is not None:
                candidate=mst.weight+e.weight-remove
                best=candidate if best is None else min(best,candidate)
        return {'minimum':mst.weight,'second':best}


class TreeIndex:
    """Binary lifting in a forest, with the two largest distinct path weights."""

    def __init__(self,graph,root=None):
        graph.require(False)
        n=graph.n
        sets=DisjointSet(n)
        for e in graph.edges:
            if not sets.union(e.u,e.v):
                raise ValueError('tree index requires a forest')
        self.graph=graph
        self.depth=[-1]*n
        self.root=[-1]*n
        parents=list(range(n))
        weights=[()]*n
        roots=list(range(n))
        if root is not None:
            graph.vertex(root)
            roots.remove(root)
            roots.insert(0,root)
        for start in roots:
            if self.depth[start]>=0:
                continue
            self.depth[start]=0
            self.root[start]=start
            stack=[start]
            while stack:
                u=stack.pop()
                for v,w,_ in graph.neighbors(u):
                    if self.depth[v]<0:
                        self.depth[v]=self.depth[u]+1
                        self.root[v]=start
                        parents[v]=u
                        weights[v]=(w,)
                        stack.append(v)
        self.up=[parents]
        self.top=[weights]
        for _ in range(1,max(1,n.bit_length())):
            p=self.up[-1]
            w=self.top[-1]
            self.up.append([p[p[u]] for u in range(n)])
            self.top.append([self._merge(w[u],w[p[u]]) for u in range(n)])

    @staticmethod
    def _merge(a,b):
        return tuple(sorted(set(a+b),reverse=True)[:2])

    def _query(self,u,v):
        self.graph.vertex(u)
        self.graph.vertex(v)
        if self.root[u]!=self.root[v]:
            return None,()
        if self.depth[u]<self.depth[v]:
            u,v=v,u
        top=()
        delta=self.depth[u]-self.depth[v]
        for k in range(len(self.up)):
            if delta>>k&1:
                top=self._merge(top,self.top[k][u])
                u=self.up[k][u]
        if u==v:
            return u,top
        for k in reversed(range(len(self.up))):
            if self.up[k][u]!=self.up[k][v]:
                top=self._merge(top,self._merge(self.top[k][u],self.top[k][v]))
                u,v=self.up[k][u],self.up[k][v]
        return self.up[0][u],self._merge(top,self._merge(self.top[0][u],self.top[0][v]))

    def lca(self,u,v):
        return self._query(u,v)[0]

    def largest(self,u,v):
        return self._query(u,v)[1]
