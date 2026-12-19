from collections import deque
from heapq import heappop,heappush
from math import inf

from .model import integer,integer_weights,unscale_weight,weight
from .weighted_blossom import WeightedBlossom


class BipartiteResult:
    def __init__(self,left,right):
        self.left=left
        self.right=right

    @property
    def pairs(self):
        return [(u,v) for u,v in enumerate(self.left) if v>=0]


class BipartiteGraph:
    def __init__(self,left,right,edges=()):
        self.left=integer(left,'left')
        self.right=integer(right,'right')
        self._adj=[{} for _ in range(left)]
        for u,v in edges:
            self.add_edge(u,v)

    def add_edge(self,u,v):
        if type(u) is not int or type(v) is not int or not (0<=u<self.left and 0<=v<self.right):
            raise ValueError('invalid bipartite edge')
        self._adj[u][v]=None

    def maximum_matching(self,method='hk'):
        if method not in ('hk','kuhn'):
            raise ValueError('matching method must be hk or kuhn')
        adj=[tuple(row) for row in self._adj]
        a=[-1]*self.left
        b=[-1]*self.right
        if method=='kuhn':
            for root in range(self.left):
                parent={root:None}
                queue=deque([root])
                found=None
                while queue and found is None:
                    u=queue.popleft()
                    for v in adj[u]:
                        p=b[v]
                        if p<0:
                            found=(u,v)
                            break
                        if p not in parent:
                            parent[p]=(u,v)
                            queue.append(p)
                while found is not None:
                    u,v=found
                    a[u],b[v]=v,u
                    found=parent[u]
            return BipartiteResult(a,b)
        while True:
            layer=[-1]*self.left
            queue=deque()
            for u,v in enumerate(a):
                if v<0:
                    layer[u]=0
                    queue.append(u)
            shortest=inf
            while queue:
                u=queue.popleft()
                if layer[u]>=shortest:
                    continue
                for v in adj[u]:
                    p=b[v]
                    if p<0:
                        shortest=layer[u]+1
                    elif layer[p]<0:
                        layer[p]=layer[u]+1
                        queue.append(p)
            if shortest==inf:
                return BipartiteResult(a,b)
            next_edge=[iter(row) for row in adj]
            for root in range(self.left):
                if a[root]>=0 or layer[root]!=0:
                    continue
                stack=[root]
                via=[]
                while stack:
                    u=stack[-1]
                    v=next(next_edge[u],None)
                    if v is None:
                        layer[u]=-1
                        stack.pop()
                        if via:
                            via.pop()
                        continue
                    p=b[v]
                    if p<0 and layer[u]+1==shortest:
                        for x,y in zip(stack,via+[v]):
                            a[x],b[y]=y,x
                        break
                    if p>=0 and layer[p]==layer[u]+1 and layer[p]<shortest:
                        stack.append(p)
                        via.append(v)

    def minimum_vertex_cover(self):
        result=self.maximum_matching()
        left={u for u,v in enumerate(result.left) if v<0}
        right=set()
        queue=deque(sorted(left))
        while queue:
            u=queue.popleft()
            for v in self._adj[u]:
                if v==result.left[u] or v in right:
                    continue
                right.add(v)
                p=result.right[v]
                if p>=0 and p not in left:
                    left.add(p)
                    queue.append(p)
        return {'left':[u for u in range(self.left) if u not in left],'right':sorted(right)}

    def minimum_edge_cover(self):
        result=self.maximum_matching()
        cover=result.pairs
        first=[None]*self.right
        for u,row in enumerate(self._adj):
            for v in row:
                if first[v] is None:
                    first[v]=u
        for u,v in enumerate(result.left):
            if v<0:
                if not self._adj[u]:
                    return None
                cover.append((u,next(iter(self._adj[u]))))
        for v,u in enumerate(result.right):
            if u<0:
                if first[v] is None:
                    return None
                cover.append((first[v],v))
        return sorted(cover)

    def edge_coloring(self):
        edges=[(u,self.left+v) for u,row in enumerate(self._adj) for v in row]
        degree=[0]*(self.left+self.right)
        for u,v in edges:
            degree[u]+=1
            degree[v]+=1
        bound=max(degree,default=0)
        table=[{} for _ in degree]
        # An endpoint of the next uncolored edge has a free color in this range.
        missing=[list(range(d)) for d in degree]
        queued=[set(row) for row in missing]
        colored={}

        def free(u):
            queue=missing[u]
            while queue[0] in table[u]:
                queued[u].remove(heappop(queue))
            return queue[0]

        def release(u,c):
            del table[u][c]
            if c<degree[u] and c not in queued[u]:
                queued[u].add(c)
                heappush(missing[u],c)

        def paint(u,v,c):
            table[u][c]=v
            table[v][c]=u
            colored[min(u,v),max(u,v)]=c

        for u,v in edges:
            a,b=free(u),free(v)
            if a!=b:
                path=[]
                x,c=u,b
                while c in table[x]:
                    y=table[x][c]
                    path.append((x,y,c))
                    x,c=y,(a if c==b else b)
                for x,y,c in path:
                    release(x,c)
                    release(y,c)
                for x,y,c in path:
                    new=a if c==b else b
                    paint(x,y,new)
            paint(u,v,b)
        colors=[colored[u,v] for u,v in edges]
        return {'count':bound,'edges':[(u,v-self.left) for u,v in edges],'colors':colors}


class Assignment:
    """Hungarian shortest augmenting paths for complete rectangular assignments."""

    def __init__(self,matrix):
        self.matrix=[list(row) for row in matrix]
        n=len(self.matrix)
        self.m=len(self.matrix[0]) if n else 0
        if n>self.m or any(len(row)!=self.m for row in self.matrix):
            raise ValueError('assignment requires a rectangular n by m matrix, n <= m')
        for row in self.matrix:
            for item in row:
                weight(item)

    def solve(self,maximum=False):
        a=self.matrix
        n,m=len(a),self.m
        if any(type(w) is float for row in a for w in row):
            weights,scale=integer_weights(w for row in a for w in row)
            result=Assignment([weights[i*m:(i+1)*m] for i in range(n)]).solve(maximum)
            result['weight']=unscale_weight(result['weight'],scale)
            return result
        sign=-1 if maximum else 1
        left=[0]*(n+1)
        right=[0]*(m+1)
        match=[0]*(m+1)
        way=[0]*(m+1)
        for row in range(1,n+1):
            match[0]=row
            cost=[inf]*(m+1)
            used=[False]*(m+1)
            j=0
            while True:
                used[j]=True
                i=match[j]
                delta=inf
                next_j=0
                for k in range(1,m+1):
                    if used[k]:
                        continue
                    alt=sign*a[i-1][k-1]-left[i]-right[k]
                    if alt<cost[k]:
                        cost[k]=alt
                        way[k]=j
                    if cost[k]<delta:
                        delta=cost[k]
                        next_j=k
                for k in range(m+1):
                    if used[k]:
                        left[match[k]]+=delta
                        right[k]-=delta
                    else:
                        cost[k]-=delta
                j=next_j
                if not match[j]:
                    break
            while j:
                k=way[j]
                match[j]=match[k]
                j=k
        pairs=sorted((i-1,j-1) for j,i in enumerate(match[1:],1) if i)
        return {'pairs':pairs,'weight':sum(a[u][v] for u,v in pairs)}


class GeneralMatching:
    def __init__(self,graph):
        graph.require(False)
        self.graph=graph

    def cardinality(self):
        g=self.graph
        neighbors=[[] for _ in range(g.n)]
        for u,v in sorted(g.simple_edge_set()):
            neighbors[u].append(v)
            neighbors[v].append(u)
        match=[-1]*g.n
        for root in range(g.n):
            if match[root]>=0:
                continue
            parent=[-1]*g.n
            base=list(range(g.n))
            seen={root}
            queue=deque([root])

            def common(a,b):
                path=set()
                while True:
                    a=base[a]
                    path.add(a)
                    if match[a]<0:
                        break
                    a=parent[match[a]]
                while base[b] not in path:
                    b=parent[match[base[b]]]
                return base[b]

            def stem(u,v,center,flower):
                while base[u]!=center:
                    mate=match[u]
                    flower.update((base[u],base[mate]))
                    parent[u]=v
                    v=mate
                    u=parent[mate]

            end=-1
            while queue and end<0:
                u=queue.popleft()
                for v in neighbors[u]:
                    if base[u]==base[v] or match[u]==v:
                        continue
                    if v==root or (match[v]>=0 and parent[match[v]]>=0):
                        center=common(u,v)
                        flower=set()
                        stem(u,v,center,flower)
                        stem(v,u,center,flower)
                        for x in range(g.n):
                            if base[x] in flower:
                                base[x]=center
                                if x not in seen:
                                    seen.add(x)
                                    queue.append(x)
                    elif parent[v]<0:
                        parent[v]=u
                        if match[v]<0:
                            end=v
                            break
                        p=match[v]
                        seen.add(p)
                        queue.append(p)
            while end>=0:
                p=parent[end]
                before=match[p]
                match[end],match[p]=p,end
                end=before
        return [(u,v) for u,v in enumerate(match) if u<v]

    def minimum_edge_cover(self):
        pairs=self.cardinality()
        used={u for pair in pairs for u in pair}
        for u in range(self.graph.n):
            if u in used:
                continue
            v=next((v for v,_,_ in self.graph.neighbors(u)),None)
            if v is None:
                return None
            pairs.append(tuple(sorted((u,v))))
        return sorted(pairs)

    def perfect_min_weight(self):
        graph,scale=self.graph.integer_weights()
        if graph is not self.graph:
            result=GeneralMatching(graph).perfect_min_weight()
            if result is not None:
                result['weight']=unscale_weight(result['weight'],scale)
            return result
        n=graph.n
        if n%2:
            return None
        cost={}
        for e in self.graph.edges:
            if e.u!=e.v:
                pair=tuple(sorted((e.u,e.v)))
                if pair not in cost or e.weight<cost[pair]:
                    cost[pair]=e.weight
        if n<=16:
            pairs=self._perfect_dp(n,cost)
        else:
            if not cost:
                return None
            low,high=min(cost.values()),max(cost.values())
            # The bonus makes every extra matched pair more valuable than any weight improvement.
            bonus=(n//2)*(high-low)+1
            edges=[(u,v,bonus+high-w) for (u,v),w in cost.items()]
            pairs=WeightedBlossom(n,edges).solve()
        if pairs is None or 2*len(pairs)!=n:
            return None
        return {'pairs':pairs,'weight':sum(cost[u,v] for u,v in pairs)}

    @staticmethod
    def _perfect_dp(n,cost):
        # Fix one unmatched vertex. Try pairing it with each remaining neighbor.
        distance={0:0}
        choice={}

        def solve(mask):
            if mask in distance:
                return distance[mask]
            bit=mask&-mask
            u=bit.bit_length()-1
            rest=mask^bit
            best=inf
            for v in range(u+1,n):
                if rest&(1<<v) and (u,v) in cost:
                    candidate=solve(rest^(1<<v))
                    if candidate==inf:
                        continue
                    candidate+=cost[u,v]
                    if candidate<best:
                        best=candidate
                        choice[mask]=(u,v)
            distance[mask]=best
            return best

        mask=(1<<n)-1
        if solve(mask)==inf:
            return None
        pairs=[]
        while mask:
            u,v=choice[mask]
            pairs.append((u,v))
            mask^=(1<<u)|(1<<v)
        return pairs
