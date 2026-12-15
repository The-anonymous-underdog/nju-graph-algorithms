from collections import deque


class WeightedBlossom:
    """Primal-dual Edmonds matching, following the course outline's E6 template."""

    def __init__(self,n,edges):
        self.n=n
        self.last=n
        size=2*n+1
        self.edge=[[None]*size for _ in range(size)]
        self.flower=[[] for _ in range(size)]
        self.label=[0]*size
        self.mate=[0]*size
        self.slack=[0]*size
        self.base=[0]*size
        self.parent=[0]*size
        self.side=[-1]*size
        self.entry=[[0]*(n+1) for _ in range(size)]
        self.queue=deque()
        largest=0
        for u,v,w in edges:
            u+=1
            v+=1
            self.edge[u][v]=(u,v,w)
            self.edge[v][u]=(v,u,w)
            largest=max(largest,w)
        for u in range(1,n+1):
            self.base[u]=u
            self.entry[u][u]=u
            self.label[u]=largest

    def _gap(self,edge):
        u,v,w=edge
        return self.label[u]+self.label[v]-2*w

    def _update_slack(self,u,x):
        old=self.slack[x]
        if not old or self._gap(self.edge[u][x])<self._gap(self.edge[old][x]):
            self.slack[x]=u

    def _reset_slack(self,x):
        self.slack[x]=0
        for u in range(1,self.n+1):
            if self.edge[u][x] is not None and self.base[u]!=x and self.side[self.base[u]]==0:
                self._update_slack(u,x)

    def _enqueue(self,x):
        if x<=self.n:
            self.queue.append(x)
        else:
            for u in self.flower[x]:
                self._enqueue(u)

    def _set_base(self,x,b):
        self.base[x]=b
        if x>self.n:
            for u in self.flower[x]:
                self._set_base(u,b)

    def _even_prefix(self,b,entry):
        ring=self.flower[b]
        i=ring.index(entry)
        if i%2:
            ring[1:]=reversed(ring[1:])
            i=len(ring)-i
        return i

    def _match(self,u,v):
        a,b,_=self.edge[u][v]
        self.mate[u]=b
        if u>self.n:
            entry=self.entry[u][a]
            i=self._even_prefix(u,entry)
            ring=self.flower[u]
            for j in range(i):
                self._match(ring[j],ring[j^1])
            self._match(entry,v)
            self.flower[u]=ring[i:]+ring[:i]

    def _augment(self,u,v):
        while True:
            old=self.base[self.mate[u]]
            self._match(u,v)
            if not old:
                return
            above=self.base[self.parent[old]]
            self._match(old,above)
            u,v=above,old

    def _common_base(self,u,v):
        seen=set()
        while u or v:
            if u:
                if u in seen:
                    return u
                seen.add(u)
                u=self.base[self.mate[u]]
                if u:
                    u=self.base[self.parent[u]]
            u,v=v,u
        return 0

    def _branch(self,u,center):
        branch=[]
        while u!=center:
            paired=self.base[self.mate[u]]
            branch.extend((u,paired))
            self._enqueue(paired)
            u=self.base[self.parent[paired]]
        return branch

    def _shrink(self,u,center,v):
        b=self.n+1
        while b<=self.last and self.base[b]:
            b+=1
        self.last=max(self.last,b)
        self.label[b]=0
        self.side[b]=0
        self.mate[b]=self.mate[center]
        self.flower[b]=[center]+self._branch(u,center)[::-1]+self._branch(v,center)
        self._set_base(b,b)
        for x in range(1,self.last+1):
            self.edge[b][x]=None
            self.edge[x][b]=None
        self.entry[b]=[0]*(self.n+1)
        for u in self.flower[b]:
            for x in range(1,self.last+1):
                candidate=self.edge[u][x]
                current=self.edge[b][x]
                if candidate is not None and (current is None or self._gap(candidate)<self._gap(current)):
                    self.edge[b][x]=candidate
                    self.edge[x][b]=self.edge[x][u]
            for x in range(1,self.n+1):
                if self.entry[u][x]:
                    self.entry[b][x]=u
        self._reset_slack(b)

    def _expand(self,b):
        ring=self.flower[b]
        for x in ring:
            self._set_base(x,x)
        u,_,_=self.edge[b][self.parent[b]]
        entry=self.entry[b][u]
        end=self._even_prefix(b,entry)
        for i in range(0,end,2):
            u,v=ring[i],ring[i+1]
            self.parent[u]=self.edge[v][u][0]
            self.side[u]=1
            self.side[v]=0
            self.slack[u]=0
            self._reset_slack(v)
            self._enqueue(v)
        self.side[entry]=1
        self.parent[entry]=self.parent[b]
        for u in ring[end+1:]:
            self.side[u]=-1
            self._reset_slack(u)
        self.base[b]=0

    def _tight_edge(self,edge):
        a,b,_=edge
        u,v=self.base[a],self.base[b]
        if self.side[v]==-1:
            self.parent[v]=a
            self.side[v]=1
            mate=self.base[self.mate[v]]
            self.slack[v]=self.slack[mate]=0
            self.side[mate]=0
            self._enqueue(mate)
        elif self.side[v]==0:
            center=self._common_base(u,v)
            if not center:
                self._augment(u,v)
                self._augment(v,u)
                return True
            self._shrink(u,center,v)
        return False

    def _label_step(self):
        # An event is a tight edge, an expandable blossom, or an exhausted label.
        step=min((self.label[u] for u in range(1,self.n+1)
                  if self.side[self.base[u]]==0),default=0)
        for b in range(self.n+1,self.last+1):
            if self.base[b]==b and self.side[b]==1:
                step=min(step,self.label[b]//2)
        for x in range(1,self.last+1):
            u=self.slack[x]
            if self.base[x]!=x or not u:
                continue
            gap=self._gap(self.edge[u][x])
            if self.side[x]==-1:
                step=min(step,gap)
            elif self.side[x]==0:
                step=min(step,gap//2)
        for u in range(1,self.n+1):
            side=self.side[self.base[u]]
            if side==0:
                if self.label[u]==step:
                    return False
                self.label[u]-=step
            elif side==1:
                self.label[u]+=step
        for b in range(self.n+1,self.last+1):
            if self.base[b]!=b:
                continue
            if self.side[b]==0:
                self.label[b]+=2*step
            elif self.side[b]==1:
                self.label[b]-=2*step
        return True

    def _search(self):
        self.queue.clear()
        for x in range(1,self.last+1):
            self.side[x]=-1
            self.slack[x]=0
        for x in range(1,self.last+1):
            if self.base[x]==x and not self.mate[x]:
                self.parent[x]=0
                self.side[x]=0
                self._enqueue(x)
        if not self.queue:
            return False
        while True:
            while self.queue:
                u=self.queue.popleft()
                if self.side[self.base[u]]==1:
                    continue
                for v in range(1,self.n+1):
                    edge=self.edge[u][v]
                    if edge is None or self.base[u]==self.base[v]:
                        continue
                    if self._gap(edge)==0:
                        if self._tight_edge(edge):
                            return True
                    else:
                        self._update_slack(u,self.base[v])
            if not self._label_step():
                return False
            for x in range(1,self.last+1):
                u=self.slack[x]
                if self.base[x]==x and u and self.base[u]!=x:
                    edge=self.edge[u][x]
                    if self._gap(edge)==0 and self._tight_edge(edge):
                        return True
            for b in range(self.n+1,self.last+1):
                if self.base[b]==b and self.side[b]==1 and self.label[b]==0:
                    self._expand(b)

    def solve(self):
        while self._search():
            pass
        return [(u-1,self.mate[u]-1) for u in range(1,self.n+1) if self.mate[u]>u]
