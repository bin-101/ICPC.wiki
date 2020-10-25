1.Datastructure<br>
SegmentTree<br>
モノイドである必要がある<br>
1:結合律を満たす　(a • b) • c = a • (b • c)<br>
2:単位元を持つ ←なくてもいい実装にできるらしい<br>
```C++
template<class T,class F>
struct SegmentTree{
    const F f;
    int size;
    vector<T> seg;
    const T unit;

    SegmentTree(int N,const F _f,const T &_unit) :f(_f),unit(_unit){
        size=1;
        while(size<N) size<<=1;
        seg.assign(2*size,unit);
    }
    void set(int k,const T &x){
        seg[k+size]=x;
    }
    void build(){
        for(int k=size-1;k>0;k--){
            seg[k]=f(seg[2*k],seg[2*k+1]);
        }
    }
    void update(int k,const T &x){
        k+=size;
        seg[k]=x;
        while(k>>=1){
            seg[k]=f(seg[2*k],seg[2*k+1]);
        }
    }
    //[a:b)
    T query(int a,int b){
        T L=unit,R=unit;
        for(a+=size,b+=size;a<b;a>>=1,b>>=1){
            if(a&1) L=f(L,seg[a++]);
            if(b&1) R=f(seg[--b],R);
        }
        return f(L,R);
    }

    T operator[](const int &k) const{
        return seg[k+size];
    }
};
```
LazySegmentTree<br>
成立する条件(特に①)<br>
①g(f(a,b),c)=f(g(a,c),g(b,c)) (a,b∈T,c∈E)<br>
②g(g(a,b),c)=g(a,h(b,c)) (a∈T,b,c∈E)<br>
③e を E の単位元とすると、 g(a,e)=a (a∈T)<br>
```C++
template<class T,class L,class F,class G,class H>
struct LazySegmentTree{
    //データ
    int sz;
    int height;
    vector<T> seg;
    vector<L> lazy;
    const T sut;
    const L lut;
    const F f;
    const G g;
    const H h;

    LazySegmentTree(int n,const T sut,const L lut,const F &f,const G &g,const H &h):sut(sut),lut(lut),f(f),g(g),h(h){
        sz=1;
        height=0;
        while(sz<n) sz<<=1,height++;
        seg.assign((sz<<1),sut);
        lazy.assign((sz<<1),lut);        
    }

    inline void set(int k,const T &x){
        seg[k+sz]=x;
    }
    inline void build(){
        for(int k=sz-1;k>0;k--){
            seg[k]=f(seg[(k<<1)],seg[(k<<1)+1]);
        }
    }
    inline T reflect(int k){
        return (lazy[k]==lut) ? seg[k]:g(seg[k],lazy[k]);
    }
    //子にlazyを伝える(updateで丸々収まる所を更新した尻ぬぐい)
    //lazy[k]とlazy[2*k]が違った場合,lazy[k]の方が後に更新されたもの
    inline void propagate(int k){
        if(lazy[k]!=lut){
            lazy[(k<<1)]=h(lazy[(k<<1)],lazy[k]);
            lazy[(k<<1)+1]=h(lazy[(k<<1)+1],lazy[k]);
            seg[k]=reflect(k);
            lazy[k]=lut;
        }
    }
    //ボトムアップで更新していく
    inline void recalc(int k){
        while(k>>=1) seg[k]=f(reflect((k<<1)),reflect((k<<1)+1));
    }
    //トップダウンで更新していく(これでseg[k]が正しい値になる)
    inline void thrust(int k){
        for(int i=height;i>0;i--) propagate(k>>i);
    }
    //[a:b)
    void update(int a,int b,const L &x){
        //トップダウンでlazy[i]!=lutのものを更新
        thrust(a+=sz);
        thrust(b+=sz-1);
        //丸々収まるところを更新
        for(int l=a,r=b+1;l<r;l>>=1,r>>=1){
            if(l&1) lazy[l]=h(lazy[l],x),l++;
            if(r&1) --r,lazy[r]=h(lazy[r],x);
        }
        //ボトムアップで新しく更新
        recalc(a);
        recalc(b);
    }

    //[a:b)
    T query(int a,int b){
        //トップダウンで関係あってlazy[i]!=lutのものを更新
        thrust(a+=sz);
        thrust(b+=sz-1);
        //更新した後は普通のセグ木と同じ
        T l=sut,r=sut;
        for(a,b+=1;a<b;a>>=1,b>>=1){
            if(a&1) l=f(l,reflect(a++));
            if(b&1) r=f(reflect(--b),r);
        }
        return f(l,r);
    }
    //セグ木と違い、log(n)かかる
    T operator[](const int k){
        return query(k,k+1);
    }

};

```
RangeTree<br>
更新には対応していない<br>
nodeに配列をもつセグメントツリー<br>
build:O(NlogN)<br>
query:O((logN)^2)<br>
queryの[l,r)のv以下の数の個数を求めよ。<br>
    →l<=x<r and y<=vを満たす解の個数を求めよ。と解釈できる。<br>
    長方形領域の処理を得意とするデータ構造<br>
```C++
template<class T>
struct RangeTree{
    int size;
    vector<vector<T>> seg;
    RangeTree(int N){
        size=1;
        while(size<N) size<<=1;
        seg.assign(2*size,vector<T>());
    }
    void set(int k,T x){
        seg[k+size].push_back(x);
    }
    void build(){
        for(int k=2*size-1;k>=size;k--){
            sort(seg[k].begin(),seg[k].end());
        }
        for(int k=size-1;k>0;k--){
            int x=seg[2*k].size()+seg[2*k+1].size();
            merge(seg[2*k].begin(),seg[2*k].end(),seg[2*k+1].begin(),seg[2*k+1].end(),back_inserter(seg[k]));
        }
    }
    //seg[k]のx以上y以下をpush
    inline void push(int k,T &x,T &y,vector<T> &ret){
        int itr1=lower_bound(seg[k].begin(),seg[k].end(),x)-seg[k].begin();
        int itr2=upper_bound(seg[k].begin(),seg[k].end(),y)-seg[k].begin();
        copy(seg[k].begin()+itr1,seg[k].begin()+itr2,back_inserter(ret));
    }

    //[a:b)のx以上y以下を全列挙
    vector<T> query(int a,int b,T x,T y){
        vector<T> ret;
        for(a+=size,b+=size;a<b;a>>=1,b>>=1){
            if(a&1) push(a,x,y,ret),a++;
            if(b&1) push(b-1,x,y,ret),b--;
        }
        return ret;
    }
};

```
BIT<br>
閉区間を考えている<br>
```C++
template<class T>
struct BIT{
    vector<T> data;

    BIT(int sz){
        data.assign(sz+2,0);
    }
    // [0,k]の合計
    T sum(int k){
        T ans=0;
        k++;
        while(k>0){
            ans+=data[k];
            k-=k&(-k);
        }
        return ans;
    }
    // data[r:l]の合計
    T sum(int r,int l){
        return sum(l)-sum(r-1);
    }
    void add(int k,T x){
        k++;
        while(k<data.size()){
            data[k]+=x;
            k+=k&(-k);
        }
    }
    void update(int k,T x){
        T pre=sum(k,k);
        add(k,x-pre);
    }
};
```
Unionfind<br>
```C++
struct UnionFind{
    int group; //集合の数
    vector<int> par;
    UnionFind(int N) : par(N,-1),group(N) {}
    
    //rootを探す
    int find(int x){
        if(par[x]<0) return x;
        else return par[x]=find(par[x]);
    }
    //集合の要素数
    int usize(int x) {return -par[find(x)];}
    //xとyが繋がっていたらfalseを返す
    bool unite(int x,int y){
        x=find(x);
        y=find(y);
        if(x==y) return false;
        group--;
        if(usize(x)<usize(y)) swap(x,y);
        par[x]+=par[y];
        par[y]=x;
        return true;
    }

    bool same(int x,int y) {return find(x)==find(y);}

};
```
重み付きUnionfind<br>
Tにできるものはアーベル群(足し算と引き算ができる代数系)<br>
```C++
template<typename T>
struct WeightedUnionFind{
    T unit;
    vector<int> par;
    vector<T> ws;
    WeightedUnionFind(int N,T unit) : par(N,-1),ws(N,unit),unit(unit) {}
    
    //初期化
    void init(int N){
        par.assign(N,-1);
        ws.assign(N,unit);
    }
    //rootを探す
    int find(int x){
        if(par[x]<0) return x;
        int r=find(par[x]); //先に圧縮
        ws[x]+=ws[par[x]];
        return par[x]=r;
        
    }
    //集合の要素数
    int usize(int x) {return -par[find(x)];}
    //xのrootを0にしたときの重さ 最初に圧縮する
    T weight(int x){find(x); return ws[x];}
    //y-x
    //これをやる前にsameで同じ集合にあるかを確認する
    T diff(int x,int y){return weight(y)-weight(x);}

    //weight(y)-weight(x)=wとなるようにmergeする
    //xとyがすでに繋がっていたらfalseを返す weightはそのまま
    bool unite(int x,int y,T w){
        w+=weight(x); w-=weight(y);
        x=find(x);
        y=find(y);
        if(x==y) return false;

        if(usize(x)<usize(y)) swap(x,y),w=-w;
        par[x]+=par[y];
        par[y]=x;
        ws[y]=w;
        return true;
    }

    bool same(int x,int y) {return find(x)==find(y);}

};
```
Bellmanford<br>
O(VE)<br>
```C++
template<typename T >
struct Edge {
  int from, to;
  T cost;
};

template<typename T>
vector<T> BellmanFord(const vector<Edge<T>> &g,int v,int s,T inf,T _inf){
    vector<T> dist(v,inf);
    dist[s]=0;
    for(int i=0;i<v-1;i++){ //不閉路を気にしない場合はここだけ
        for(auto &e:g){
            if(dist[e.from]==inf) continue;
            chmin(dist[e.to],dist[e.from]+e.cost);
        }
    }
    
    //負の無限大になるところを調べる _infにする
    for(int i=0;i<v-1;i++){
        for(auto &e:g){
            if(dist[e.from]==inf) continue;
            if(dist[e.from]==_inf) dist[e.to]=_inf;
            else if(dist[e.from]+e.cost<dist[e.to]) dist[e.to]=_inf; //_infを使用
        }
    }
    return dist;
}
```
Kruskal<br>
O(ElogV)<br>
```C++
struct UnionFind{
    int group; //集合の数
    vector<int> par;
    vector<int> es;
    UnionFind(int N) : par(N,-1),es(N,0),group(N) {}
    
    //初期化
    void init(int N){
        par.assign(N,-1);
        es.assign(N,0);
        group=N;
    }
    //rootを探す
    int find(int x){
        if(par[x]<0) return x;
        else return par[x]=find(par[x]);
    }
    //集合の要素数
    int usize(int x) {return -par[find(x)];}
    //集合の辺の数
    int esize(int x) {return es[find(x)];}
    //xとyが繋がっていたらfalseを返す
    bool unite(int x,int y){
        x=find(x);
        y=find(y);
        es[x]++;
        if(x==y) return false;
        group--;
        if(usize(x)<usize(y)) swap(x,y);
        par[x]+=par[y];
        es[x]+=es[y];
        par[y]=x;
        return true;
    }

    bool same(int x,int y) {return find(x)==find(y);}

};
template<class T >
struct Edge {
  int src, to;
  T cost;

  Edge(int to, T cost) : src(-1), to(to), cost(cost) {}

  Edge(int src, int to, T cost) : src(src), to(to), cost(cost) {}

};

template<class T>
T Kruskal(vector<Edge<T>> &edges,int V){
    sort(edges.begin(),edges.end(),[](const Edge<T> &a,const Edge<T> &b){
        return (a.cost<b.cost);
    });
    UnionFind tree(V);
    T ans=0;
    for(auto &e:edges){
        if(tree.unite(e.src,e.to)){
            ans+=e.cost;
        } 
    }
    return ans;
}
```
WarshallFloyd<br>
O(V^3)<br>
負辺があっても動作する。負閉路が存在する場合はそれも検出する(ある頂点 kから kへの最短路が負ならば負閉路が存在)。←らしい<br>
build()をした後、1辺を追加するのはO(N^2)で済む<br>
```C++
template<class T>
struct WarshallFloyd{
    int n;
    T inf;
    vector<vector<T>> table;

    inline WarshallFloyd(int n):n(n),inf(numeric_limits<T>::max()){
        init();
    }
    inline void init(){
        table.assign(n,vector<T>(n,inf));
    }

    inline void add(const int from,const int to,const T v){
        table[from][to]=v;
    }

    void build(){
        //A->Aを0にする
        for(int i=0;i<n;i++){
            chmin(table[i][i],0);
        }
        for(int k=0;k<n;k++){
            for(int i=0;i<n;i++){
                for(int j=0;j<n;j++){
                    if(table[i][k]==inf || table[k][j]==inf) continue;
                    chmin(table[i][j],table[i][k]+table[k][j]);
                }
            }
        }
    }
    inline T query(const int from,const int to){
        return table[from][to];
    }

    inline void adbuild(const int from,const int to,const T v){
        if(!chmin(table[from][to],v)) return;
        for(int i=0;i<n;i++){
            for(int j=0;j<n;j++){
                if(table[i][from]==inf || table[to][j]==inf) continue;
                chmin(table[i][j],table[i][from]+table[to][j]+v);
            }
        }
    }

    T sum(){
        ll ret=0;
        for(int i=0;i<n;i++){
            for(int j=i+1;j<n;j++){
                ret+=table[i][j];
            }
        }
        return ret;
    }
};
```
トポロジカルソート<br>
トポロジカルソートができる⇔DAG(閉路がない有向グラフ)である<br>
木はDAG<br>
edgeなどを使う場合には、eの所をe.toにする必要がある<br>
O(V+E)<br>
```C++
using Graph=vector<vector<int>>;

//DAGではない場合、空のvectorを返す
template<typename G>
vector<int> TopologicalSort(G &v){
    int sz=(int)v.size();
    vector<int> cnt(sz,0);
    vector<int> ret;
    stack<int> st;
    for(int i=0;i<sz;i++){
        for(auto &e:v[i]){
            cnt[e]++;
        }
    }
    for(int i=0;i<sz;i++){
        if(cnt[i]==0) st.push(i);
    }
    while(!st.empty()){
        int now=st.top(); st.pop();
        ret.push_back(now);
        for(auto &e:v[now]){
            cnt[e]--;
            if(cnt[e]==0) st.push(e);
        }
    }
    if(ret.size()!=sz) return vector<int>();
    return ret; 
}
```
強連結成分分解<br>
O(V+E)<br>
最後にソートして多重辺を消している<br>
```C++
using Graph=vector<vector<int>>;


template<typename G>
struct StronglyConnectedComponents{
    const G &g;
    Graph rg;
    int sz;
    vector<int> comp,order;
    vector<bool> used;
    Graph x; //強連結成分分解をしてできたグラフ
    int group;

    StronglyConnectedComponents(G &g):g(g),sz(g.size()),rg(g.size()),comp(g.size(),-1),used(g.size(),false){
        for(int i=0;i<sz;i++){
            for(auto e:g[i]){
                rg[e].push_back(i);
            }
        }
        for(int i=0;i<sz;i++){
            if(!used[i]) dfs(i); 
        }
        int ptr=0;
        for(int i=sz-1;i>=0;i--){
            int x=order[i];
            if(comp[x]==-1) rdfs(x,ptr),ptr++;
        }
        group=ptr;
    }

    int operator[](int k){
        return comp[k];
    }

    void dfs(int idx){
        used[idx]=true;
        for(auto e:g[idx]){
            if(!used[e]) dfs(e);
        }
        order.push_back(idx);
    }
    void rdfs(int idx,const int ptr){
        comp[idx]=ptr;
        for(int to:rg[idx]){
            if(comp[to]==-1) rdfs(to,ptr);
        }
    }
    void build(){
        x.resize(group);
        for(int i=0;i<sz;i++){
            for(auto to:g[i]){
                int s=comp[i],t=comp[to];
                if(s==t) continue;
                x[s].push_back(t);
            }
        }
        for(int i=0;i<group;i++){
            sort(x[i].begin(),x[i].end());
            x[i].erase(unique(x[i].begin(),x[i].end()),x[i].end());        
        }
    }
};
```
二部グラフ<br>
0 or 1で色を付ける<br>
-1は頂点0とつながってない部分<br>
不可能ならば空のvectorを返す<br>
```C++
using pii=pair<int,int>;

using Graph=vector<vector<int>>;

template<typename G>
vector<int> bipartite(const G &g){
    vector<int> color(g.size(),-1);
    stack<pii> st;
    st.push({0,0});
    while(!st.empty()){
        int idx,nc;
        tie(idx,nc)=st.top();
        st.pop();
        for(auto next:g[idx]){
            if(color[next]==-1){
				color[next]=nc^1;
                st.push({next,nc^1});  //++++++++++++++++++++
            }else{
                if(color[next]!=nc^1) return vector<int>();  //+++++++++++
            }
        }
    }
    return color;
}
```
HLD<br>
計算量:列に対する計算量がXのとき O(XlogN)　←列と列をマージする計算量はO(1)としていそう<br>
```C++
using Graph=vector<vector<int>>;

struct HLD{
    Graph &g;
    vector<int> sz,head,par,in,dep,out,rev;
    //sz[i]:頂点iの子孫の数
    //同じ列のものはinが連続している
    HLD(Graph &g):g(g),sz(g.size(),1),head(g.size()),par(g.size()),rev(g.size()),in(g.size()),out(g.size()),dep(g.size()){}

    void dfs_sz(int idx,int p,int d){
        par[idx]=p;
        dep[idx]=d;
        if(g[idx].size() && g[idx][0]==p) swap(g[idx][0],g[idx].back());
        for(int &to:g[idx]){
            if(to==p) continue;
            dfs_sz(to,idx,d+1);
            sz[idx]+=sz[to];
            if(sz[g[idx][0]]<sz[to]) swap(g[idx][0],to);
        }
    }

    void dfs_hld(int idx,int p,int &times){
        in[idx]=times++;
        rev[in[idx]]=idx;
        for(int to:g[idx]){
            if(to==p) continue;
            head[to]=(to==g[idx][0] ? head[idx]:to);
            dfs_hld(to,idx,times);
        }
        out[idx]=times;
    }
    //rootは根
    void build(int root=0){
        dfs_sz(root,-1,1);
        int times=0;
        head[root]=root;
        dfs_hld(root,-1,times);
    }

    int lca(int u,int v){
        while(true){
            if(in[u]>in[v]) swap(u,v); //vの方を深くする
            if(head[u]==head[v]) return u;
            v=par[head[v]];
        }
    }
    //uとvの最短距離
    int dis(int u,int v){
        int p=lca(u,v);
        return dep[u]+dep[v]-dep[p]*2;
    }
    //辺に対しては子孫の方に値を流す
    //Qは列に対して、Fは列と列に対して
    //q(親,子孫+1) 半開区間なことに注意
    template<typename T,typename Q,typename F>
    T query(int u,int v,const T &unit,const Q &q,const F &f,bool ed=false){
        T l=unit,r=unit; //l:v r:u
        for(;;v=par[head[v]]){
            if(in[u]>in[v]) swap(u,v),swap(l,r); //vの方を深くする
            if(head[u]==head[v]) break;
            l=f(q(in[head[v]],in[v]+1),l); //[)の形？
        }
        return f(f(q(in[u]+ed,in[v]+1),l),r); //rを反転させていることに注意
    }

    template<typename Q>
    void add(int u,int v,const Q &q,bool ed=false){
        for(;;v=par[head[v]]){
            if(in[u]>in[v]) swap(u,v);
            if(head[u]==head[v]) break;
            q(in[head[v]],in[v]+1);
        }
        q(in[u]+ed,in[v]+1);
    }
};
```
LCA<br>
LCAに特化したHLD<br>
構築にO(N)、クエリにO(logN)<br>
depは根が1<br>
```C++
using Graph=vector<vector<int>>;

struct LCA{
    Graph g;
    vector<int> sz,head,par,in,dep;
    LCA(Graph &g):g(g),sz(g.size(),1),head(g.size()),par(g.size()),in(g.size()),dep(g.size()){}

    void dfs_sz(int idx,int p,int d){
        par[idx]=p;
        dep[idx]=d;
        if(g[idx].size() && g[idx][0]==p) swap(g[idx][0],g[idx].back());
        for(int &next:g[idx]){
            if(next==p) continue;
            dfs_sz(next,idx,d+1);
            sz[idx]+=sz[next];
            if(sz[g[idx][0]]<sz[next]) swap(g[idx][0],next);
        }
    }

    void dfs_hld(int idx,int p,int &times){
        in[idx]=times++;
        for(int next:g[idx]){
            if(next==p) continue;
            head[next]=(next==g[idx][0] ? head[idx]:next);
            dfs_hld(next,idx,times);
        }
    }
    //rootは根
    void build(int root){
        dfs_sz(root,-1,1);
        int times=0;
        dfs_hld(root,-1,times);
    }

    int lca(int u,int v){
        while(true){
            if(in[u]>in[v]) swap(u,v); //vの方を深くする
            if(head[u]==head[v]) return u;
            v=par[head[v]];
        }
    }
    //uとvの最短距離
    int dis(int u,int v){
        int p=lca(u,v);
        return dep[u]+dep[v]-dep[p]*2;

    }
};
```
木の直径<br>
木の直径(最遠頂点間の距離)を求める<br>
p.second,q.secondが直径になる一つの組み合わせ<br>
```C++
//辺 fromがない
template<typename T >
struct edge{
  int to;
  T cost;
};

template<typename T>
using WeightGraph=vector<vector<edge<T>>>;

template<typename T>
pair<T,int> dfs(const WeightGraph<T> &g,int idx,int par){
    pair<T,int> ret(0,idx);
    for(auto &e:g[idx]){
        if(e.to==par) continue;
        auto koho=dfs(g,e.to,idx);
        koho.first=koho.first+e.cost;
        chmax(ret,koho);
    }
    return ret;
}

template<typename T>
T Diameter(const WeightGraph<T> &g){
    auto p=dfs(g,0,-1);
    auto q=dfs(g,p.second,-1);
    return q.first;
}

```
Dinic<br>
O(EV^2) 実際はこれより早い<br>
```C++
template<typename T>
struct Dinic{
    struct edge{
        int to;
        T cap;
        int rev;
    };
    const T inf; //一度に流れる最大値
    const T zero;
    int sz;
    vector< vector<edge> > graph;
    vector<int> dist,iter;

    Dinic(const int n,const T inf,const T zero) : inf(inf),zero(zero),graph(n),sz(n){}

    void add_edge(const int from,const int to,const T cap){
        graph[from].emplace_back((edge){to,cap,(int)graph[to].size()});
        graph[to].emplace_back((edge){from,0,(int)graph[from].size()-1});
    }

    bool bfs(int s,int t){
        dist.assign(sz,-1);
        queue<int> que;
        dist[s]=0;
        que.push(s);
        while(!que.empty() && dist[t]==-1){
            int now=que.front();
            que.pop();
            for(auto &e:graph[now]){
                if(e.cap>0 && dist[e.to]==-1){
                    dist[e.to]=dist[now]+1;
                    que.push(e.to);
                }
            }
        }
        return dist[t]!=-1;
    }

    T dfs(int idx,const int t,T flow){
        if(idx==t) return flow;
        for(int &i=iter[idx];i<graph[idx].size();i++){
            edge &e=graph[idx][i];
            if(e.cap>0 && dist[idx]<dist[e.to]){
                T d=dfs(e.to,t,min(flow,e.cap));
                if(d>0){
                    e.cap-=d;
                    graph[e.to][e.rev].cap+=d;
                    return d;
                }
            }
        }
        return zero;
    }

    T max_flow(int s,const int t){
        T ret=0;
        while(bfs(s,t)){
            iter.assign(sz,0);
            T f=0;
            while((f=dfs(s,t,inf))>zero) ret+=f;
        }
        return ret;
    }
};
```
Ford-Fulkerson<br>
O(FE)
Fは最大流でEは辺の数（実際はこれよりまし）<br>
```C++
template<class T>
struct FordFulkerson{
    struct edge{
        int to;
        T cap;
        int rev;
    };
    const T inf;
    vector< vector<edge> > graph;
    vector<int> used;
    int now;

    FordFulkerson(const int n) : inf(numeric_limits<T>::max()),now(0){
        graph.resize(n);
        used.assign(n,-1); //全要素を-1にする
    }

    void add_edge(const int from,const int to,const T cap){
        graph[from].emplace_back((edge){to,cap,(int)graph[to].size()});
        graph[to].emplace_back((edge){from,0,(int)graph[from].size()-1});
    }

    T dfs(int s,const int t,T ret){
        if(s==t) return ret;
        used[s]=now;
        for(edge &e:graph[s]){
            if(e.cap>0 && used[e.to]!=now){
                T d=dfs(e.to,t,min(ret,e.cap));
                if(d>0){
                    e.cap-=d;
                    graph[e.to][e.rev].cap+=d;
                    return d;
                }
            }
        }
        return 0;
    }

    T max_flow(int s,const int t){
        T ret=0;
        for(T f;(f=dfs(s,t,inf))>0;now++){
            ret+=f;
        }
        return ret;
    }
};
```
二部マッチング<br>
グラフのインデックスに注意(右と左で分けているわけじゃない)<br>
```C++
using Graph=vector<vector<int>>;


struct BipartiteMatching{
    Graph graph;
    vector<int> match,used;
    int now,sz;

    BipartiteMatching(int n):sz(n),graph(n),used(n,-1),match(n,-1),now(0){}

    void add_edge(int u,int v){
        graph[u].push_back(v);
        graph[v].push_back(u);
    }

    bool dfs(int idx){
        used[idx]=now;
        for(int to:graph[idx]){
            int to_match=match[to];
            if(to_match==-1 || (used[to_match]!=now && dfs(to_match) )  ){
                match[idx]=to;
                match[to]=idx;
                return true;
            }
        }
        return false;
    }

    int bipartite_matching(){
        int ret=0;
        for(int i=0;i<sz;i++){
            if(match[i]==-1){
                ret+=dfs(i);
                now++;
            }
        }
        return ret;
    }
};
```
RollingHash<br>
最初にinit()を呼び出してbaseを決める必要がある<br>
```C++
using u64=uint_fast64_t;
//vector<int> or string
template<typename T>
struct RollingHash{
    static const u64 MASK30=((u64)1<<30)-1;
    static const u64 MASK31=((u64)1<<31)-1;
    static const u64 MOD=((u64)1<<61)-1;
    static const u64 POSITIVIZER=MOD*7;
    static u64 base;
    static int sz;
    static vector<u64> power;
    vector<u64> hash;

    RollingHash(const T &v){
        int vz=(int)v.size();
        expand(vz);
        hash.assign(vz+1,0);
        for(int i=1;i<=vz;i++){
            hash[i]=calc_mod( mul(hash[i-1],base)+v[i-1] );
        }
    }
    //powerの配列を拡張
    static void expand(int vz){
        if(vz>sz){
            power.resize(vz+1);
            for(int i=sz+1;i<=vz;i++){
                power[i]=calc_mod( mul(power[i-1],base) );
            }
            sz=vz;
        }
    }

    static void init(){
        srand((unsigned)time(NULL));
        base=rand()%(1<<8)+129;
        power.push_back(1);
    }


    inline u64 get(int begin,int len){
        return calc_mod(hash[begin+len]+POSITIVIZER-mul(hash[begin],power[len]));
    }
    inline int size(){
        return (int)hash.size()-1;
    }

    static inline u64 mul(u64 l,u64 r){
        u64 lu=l>>31;
        u64 ld=l&MASK31;
        u64 ru=r>>31;
        u64 rd=r&MASK31;
        u64 middle=ld*ru+lu*rd;
        return ((lu*ru)<<1)+ld*rd+((middle&MASK30)<<31)+(middle>>30);
    }

    static inline u64 calc_mod(u64 x){
        x=(x&MOD)+(x>>61);
        if(x>=MOD) x-=MOD;
        return x;
    }
    //a+bの文字列のハッシュ値
    static u64 connect(u64 a,u64 b,int bz){
        expand(bz);
        return calc_mod(mul(a,power[bz])+b);
    }
};
template<typename T>
using RH=RollingHash<T>;
using RHs=RollingHash<string>;

template<typename T> u64 RollingHash<T>::base;
template<typename T> int RollingHash<T>::sz=0;
template<typename T> vector<u64> RollingHash<T>::power;
```
Z-algorithm<br>
各iについてSとS[i:|S|-1]のprefixの長さ<br>
```C++
vector<int> z_algorithm(const string &s){
    int c=0,N=(int)s.size();
    vector<int> Z(N,0);
    for(int i=1;i<N;i++){
        int l=i-c;
        if(i+Z[l]<c+Z[c]){
            Z[i]=Z[l];
        }else{
            int j=max(0,c+Z[c]-i);
            while(i+j<N && s[j]==s[i+j]) j++;
            Z[i]=j;
            c=i;
        }
    }
    Z[0]=N;
    return Z;
}
```
KMP<br>
文字列S[0,i-1]の接頭辞と接尾辞が最大何文字一致しているか<br>
ただし、|S[0,i-1]|未満のもののみを考慮<br>
aabaabaaa<br>
_010123452<br>
```C++
//T=string or vector<ll>
template<class T>
struct KMP{
    T x;
    vector<int> table;

    KMP(const T &s){
        init(s);
    }
    void init(const T &s){
        x=s;
        int m=(int)s.size();
        table.assign(m+1,-1);
        int j=-1;
        for(int i=0;i<m;i++){
            while(j>=0 && x[i]!=x[j]) j=table[j];
            table[i+1]=++j;
        }
    }
    int period(int i){ //S[0:i-1]において、どれぐらいずらしたら一致するか
        return i-table[i];
    }
    //Sを検索する
    //ansにSが始まるindexを返す
    vector<int> query(const T &S){
        int n=(int)S.size(),m=(int)x.size();
        vector<int> ans;
        int k=0;
        for(int i=0;i<n;i++){
            while(k>=0 && S[i]!=x[k]) k=table[k];
            k++;
            if(k>=m) ans.push_back(i-m+1),k=table[k];
        }
        return ans;
    }
};
```
Manacher<br>
```C++
struct Manacher{
    //受け取る文字列
    const string S;
    //$a$b$c$ のようにSを加工したもの
    string T;
    //半径を記録する
    //VはS、WはT
    vector<int> V,W;

    //左端(0-indexed)と長さを返す
    inline pair<int,int> findS(int idx){
        pair<int,int> ret;
        ret.first=idx-V[idx]+1;
        ret.second=V[idx]*2-1;
        return ret;
    }

    //左端(0-indexed)と長さを返す
    //$を中心にすることを前提にしている
    inline pair<int,int> findT(int idx){
        pair<int,int> ret;
        ret.first=(idx-W[idx]+1)/2;
        ret.second=W[idx]-1;
        return ret;
    }
    //{長さ、始点}を全てvectorに突っ込む
    //代入する部分を入れ替えれば{始点、長さ}になる
    vector<pair<int,int>> makeV(){
        vector<pair<int,int>> ret(S.size()*2-1);

        for(int i=0;i<S.size();i++){
            int idx,len;
            tie(idx,len)=findS(i);
            ret[i]={len,idx};
        }
        int cnt=S.size();
        for(int i=2;i+1<T.size();i+=2){
            int idx,len;
            tie(idx,len)=findT(i);
            ret[cnt++]={len,idx};
        }
        return ret;
    }

    Manacher(string &S) :S(S){
        start(S,V);
        //Tをつくる
        T.resize(2*S.size()+1);
        for(int i=0;i<S.size();i++){
            T[i*2]='$';
            T[i*2+1]=S[i];
        }
        T[2*S.size()]='$';
        start(T,W);
    }

    void start(const string &S,vector<int> &V){
        //Sの処理
        int i=0,r=0;
        V.resize(S.size());
        while(i<S.size()){
            while(i-r>=0 && i+r<S.size() && S[i-r]==S[i+r]) r++;
            V[i]=r;
            int k=1;
            while(i-k>=0 && i+k<S.size() && k+V[i-k]<r) V[i+k]=V[i-k],k++;
            i+=k; r-=k;
        }
    }


};
```
エラトステネスの篩<br>
Nまでの素数を数える<br>
O(NlogN)<br>
```C++
struct sieve{

    vector<bool> is_prime;
    vector<int> prime;

    sieve(int N){
        is_prime.assign(N+1,true);

        is_prime[0]=is_prime[1]=false;

        for(int i=2;i<=N;i++){
            if(is_prime[i]){
                prime.push_back(i);
                for(int j=2*i;j<=N;j+=i) is_prime[j]=false;
            }
        }
    }

    bool judge(int x){
        return is_prime[x];
    }

    int size(){
        return prime.size();
    }
};
```
繰り返し2乗法<br>
```C++
ll mypow(ll x,ll N){
    ll ret=1;
    while(N>0){
        if(bitUP(N,0)) ret*=x;
        x*=x;
        N>>=1;
    }
    return ret;
}
```
二項係数(modなし)<br>
O(N^2)<br>
```C++
template<class T>
vector<vector<T>> Binominal(int n){
    vector<vector<T>> table(n+1,vector<T>(n+1,0));
    table[0][0]=1;
    for(int i=1;i<=n;i++){
        table[i][0]=1;
        for(int j=1;j<=i;j++){
            table[i][j]=table[i-1][j-1]+table[i-1][j];
        }
    }
    return table;
};
```
分割数<br>
O(NM)<br>
n個のもの(区別できない)をm個以下に分割する方法<br>
<=> nをm個の非負整数の和で表す組み合わせ<br>
```C++
template<typename T>
vector<vector<T>> Partition(int n,int m){
    vector<vector<T>> dp(n+1,vector<T>(m+1));
    dp[0][0]=1;
    for(int i=0;i<=n;i++){
        for(int j=1;j<=m;j++){
            if(i-j>=0) dp[i][j]=dp[i-j][j]+dp[i][j-1];
            else dp[i][j]=dp[i][j-1];
        }
    }
    return dp;
};
```
Stirling2<br>
O(NlogM)<br>
n個のもの(区別できる)をm個に分割する方法(0個の箱があってはいけない)<br>
→見分けのつくボールがn個<br>
→見分けのつかない箱がm個<br>
→どの箱にも最低1個入れる入れ方は？？<br>
```C++
template<typename T>
T Stirling2(int n,int m,Binominal &B){
    T ret=0;
    for(int i=0;i<=m;i++){
        //m-i個にボールを入れないときの組み合わせ
        auto add=T(i).pow(n)*B.com(m,i);
        if((m-i)&1) ret-=add;
        else ret+=add;
    }
    return ret*B.finv[m];
};
```
Stirling2_table<br>
O(NM)<br>
```C++
template<typename T>
vector<vector<T>> Stirling2_table(int n,int m){
    vector<vector<T>> dp(n+1,vector<T>(m+1,0));
    dp[0][0]=1;
    for(int i=1;i<=n;i++){
        for(int j=1;j<=min(i,m);j++){
            dp[i][j]=dp[i-1][j]*j+dp[i-1][j-1];
        }
    }
    return dp;
};
```
Doubling<br>
```C++
struct Doubling{
    vector<vector<int>> table;
    const int LOG;
    const int size;

    Doubling(int sz,ll lim_t) :LOG(64-__builtin_clzll(lim_t)),size(sz){
        table.resize(LOG,vector<int>(sz,-1));
    }
    void set_next(int k,int x){
        table[0][k]=x;
    }
    void build(){
        for(int k=0;k+1<LOG;k++){
            for(int i=0;i<size;i++){
                if(table[k][i]==-1) table[k+1][i]=-1;
                else table[k+1][i]=table[k][table[k][i]];
            }
        }
    }
    int query(int k,ll t){
        for(int i=LOG-1;i>=0;i--){
            if(bit(t,i)) k=table[i][k];
            if(k==-1) return -1;
        }
        return k;
    }

};
```
FFT<br>
多項式の掛け算を高速化するアルゴリズム　O(nlogn) n:aの要素数<br>
a[]={0,1,2} b[]={1,3,5,7} ans[]={0,1,5,11,17,14}<br>
15bit毎に分けることで誤差死を回避することができる(maspyさんの記事参照)<br>
```C++
namespace FFT{
    using DD=double;
    const double PI=acosl(-1);
    //配列のサイズ　2の累乗
    int vz=1;

    //自作の複素数
    struct C{
        DD x,y;
        C():x(0),y(0){}
        C(DD x,DD y) :x(x),y(y){}
        inline C operator*(const C &c) const noexcept{return C(x*c.x-y*c.y,x*c.y+y*c.x);};
        inline C operator+(const C &c) const noexcept{return C(x+c.x,y+c.y);};
        inline C operator-(const C &c) const noexcept{return C(x-c.x,y-c.y);};
        inline void operator*=(const C &c)noexcept{
            DD tx=x*c.x-y*c.y;
            y=x*c.y+y*c.x;
            x=tx;
        }
    };
    //tのbitの長さ　ex3(011)→2
    inline int bit_num(int t){
        return 32-__builtin_clz(t);
    }

    //ビットを反転
    //例えば,a=6(110) n=3 ->a=3(011)
    inline int bit_rev(int a,int n){
        if(a==0) return a;

        int r=0;

        if(n%2==1){
            r|=( (a>>(n/2)) &1)<<(n/2);
        }

        for(int i=0;i<n/2;i++){
            r|=( (a>>i) &1)<<(n-1-i);
            r|=( (a>>(n-1-i)) &1)<<i;
        }

        return r;
    }

    inline void bit_rev_copy(const vector<C> &a,vector<C> &A,int n){
        for(int i=0;i<vz;i++){
            A[bit_rev(i,n)]=a[i];
        }
    }

    //invがtrue→逆変換
    vector<C> dft(const vector<C> &a,bool inv=false){
        vector<C> A(a.size());
        int lg_n=bit_num(vz)-1;
        bit_rev_copy(a,A,lg_n);

        if(inv){
            for(int i=0;i<vz;i++){
                A[i].y*=-1;
            }
        }
        //ボトムアップ下からs段目
        for(int s=1;s<=lg_n;s++){
            int m=1<<s;
            C omega_m(cos(2.0*PI/m),sin(2.0*PI/m)),omega(1.0,0);
            for(int j=0;j<m/2;j++){
                for(int k=j;k<vz;k+=m){
                    C t=omega*A[k+m/2],u=A[k];
                    A[k]=u+t;
                    A[k+m/2]=u-t;
                }
                omega*=omega_m;
            }
        }
        if(inv){
            for(int i=0;i<vz;i++){
                A[i].x/=vz;
            }
        }
        return A;

    }
    //これを外部から使う
    template<typename T>
    vector<ll> multiply(const vector<T> &a,vector<T> &b){
        
        int rz=a.size()+b.size()-1;
        vz=1<<(bit_num(rz-1));

        vector<C> A(vz),B(vz);
        for(int i=0;i<a.size();i++) A[i].x=a[i];
        for(int i=0;i<b.size();i++) B[i].x=b[i];
        
        //DFTをする
        A=dft(A); B=dft(B);
        for(int i=0;i<vz;i++) A[i]*=B[i];

        //逆変換をする
        A=dft(A,true);

        vector<ll> ret(rz);
        for(int i=0;i<rz;i++) ret[i]=round(A[i].x);
        return ret;
    }
};
```
ModInt<br>
```C++
//割り算
pow(MOD-2)
// テーブルを作る前処理
void COMinit() {
    fac[0] = fac[1] = 1;
    finv[0] = finv[1] = 1;
    inv[1] = 1;
    for (int i = 2; i < MAX; i++){
        fac[i] = fac[i - 1] * i % MOD;
        inv[i] = MOD - inv[MOD%i] * (MOD / i) % MOD;
        finv[i] = finv[i - 1] * inv[i] % MOD;
    }
}

// 二項係数計算
long long COM(int n, int k){
    if (n < k) return 0;
    if (n < 0 || k < 0) return 0;
    return fac[n] * (finv[k] * finv[n - k] % MOD) % MOD;
}

```
行列<br>
二重ベクトルを扱うことに注意<br>
```C++
template<typename T,typename F,typename G>
struct Matrix{
    vector<vector<T>> x;
    F plus;
    G mul;

    Matrix(){}
    Matrix(int h,int w,
        const F plus,const G mul)
            :x(h,vector<T>(w,0)),plus(plus),mul(mul){}

    Matrix(const vector<vector<T>> &x,
        const F plus,const G mul)
            :x(x),plus(plus),mul(mul){}

    inline int height()const{return (int)x.size();}

    inline int width()const{return (int)x[0].size();}

    inline vector<T> &operator[](int k){
        return x[k];
    }
    inline const vector<T> &operator[](int k)const{
        return x[k];
    }
    //O(hw)
    inline Matrix &operator+=(const Matrix &rhs)noexcept{
        int h=height(),w=width();
        assert(h==rhs.height() && w==rhs.width());
        for(int i=0;i<h;i++){
            for(int j=0;j<w;j++) x[i][j]=plus(x[i][j],rhs[i][j]);
        }
        return (*this);
    }
    //O(hw*rw) 
    inline Matrix &operator*=(const Matrix &rhs)noexcept{
        x=((*this)*rhs).x;
        return (*this);
    }
    inline Matrix operator+(const Matrix &rhs)const noexcept{
        return Matrix(*this)+=rhs;
    }
    //O(hw*rw)
    inline Matrix operator*(const Matrix &rhs)const noexcept{
        int h=height(),w=width(),rw=rhs.width();
        assert(w==rhs.height());
        vector<vector<T>> res(h,vector<T>(rw,0));
        
        for(int i=0;i<h;i++){
            for(int j=0;j<rw;j++){
                for(int k=0;k<w;k++){
                    res[i][j]=plus(res[i][j],mul(x[i][k],rhs[k][j]));
                }
            }
        }
        return Matrix(res,plus,mul);
    }
    //単位行列にする　元々0で埋め尽くされていると仮定
    void I(Matrix &m)const noexcept{
        assert(m.height()==m.width());
        for(int i=0;i<m.height();i++){
            m[i][i]=1;
        }
    }
    //O(N^3logk)
    inline Matrix pow(ll k)const noexcept{
        assert(height()==width());
        Matrix res(height(),width(),plus,mul),t(x,plus,mul);
        I(res);
        while(k>0){
            if(k&1){
                res*=t;
            }
            t*=t;
            k>>=1;
        }
        return res;
    }
    //inline Matrix
    friend ostream &operator<<(ostream &os,const Matrix &m){
        int h=m.height(),w=m.width();
        os<<endl;
        for(int i=0;i<h;i++){
            for(int j=0;j<w;j++){
                if(j) os<<',';
                os<<m[i][j];
            }
            os<<endl;
        }
        return os;
    }


};

/*
    auto plus=[](u64 a,u64 b){
        return a^b;
    };
    auto mul=[](u64 a,u64 b){
        return a&b;
    };
*/
```
幾何
```C++
using DD=double;


#define EPS 1e-10
#define eq(a,b) (abs( (a) - (b) )<EPS)
const DD PI=acosl(-1.0);
constexpr DD INF=1LL<<62;

//点
using P=complex<DD>;
//ベクトル
using V=P;
//線分
struct Segment{
    P a,b;
    Segment()=default;
    Segment(P a,P b) :a(a),b(b){}
    Segment(DD ax,DD ay,DD bx,DD by):a(ax,ay),b(bx,by){}
    Segment(DD r,P a) :a(a),b(a+polar(1.0,r)){} 

};
//直線
using Line=Segment;
//円
struct Circle{
    P p;
    DD r;
    Circle()=default;
    Circle(P p,DD r):p(p),r(r){}
};
using Polygon=vector<P>;

//++++++++++++++++基本計算++++++++++++++//
inline DD torad(const DD &deg){return deg*PI/180;}
inline DD todeg(const DD &rad){return rad*180/PI;}
//内積
inline DD dot(const V &a,const V &b){
    return real(a*conj(b));
}
//外積
inline DD cross(const V &a,const V &b){
    return imag(conj(a)*b);
}
//ベクトルvを反時計回りにr度回転
inline V rotate(const V &v,const DD r){
    return v*V(cos(r),sin(r));
}
inline bool xy(const P &a,const P &b){
    if(real(a)+EPS<=real(b)) return true;
    if(eq(real(a),real(b)) && imag(a)+EPS<imag(b)) return true;
    return false;
}
inline bool yx(const P &a,const P &b){
    if(imag(a)+EPS<imag(b)) return true;
    if(eq(imag(a),imag(b)) && real(a)+EPS<real(b)) return true;
    return false;
}

//++++++++++++++++平行や直交+++++++++++++++//
inline bool isOrthogonal(const V &a,const V &b){
    return eq(dot(a,b),0.0);
}
inline bool isOrthogonal(const Segment &a,const Segment &b){
    return eq(dot(a.a-a.b,b.a-b.b),0);
}
inline bool isParallel(const V &a,const V &b){
    return eq(cross(a,b),0.0);
}
inline bool isParallel(const Segment &a,const Segment &b){
    return eq(cross(a.a-a.b,b.a-b.b),0);
}
//線分a-bに対してcがどの位置にあるか
//ccwの簡略版 反時計回り:1 時計回り:-1 直線上:0
inline int ccw(const P &a,const P &b,const P &c){
    DD cr=cross(b-a,c-a);
    if(cr>EPS) return 1;
    if(cr<-EPS) return -1;
    return 0;
}

//線分a-bに対してcがどの位置にあるか
//反時計回り:1　時計回り:-1 直線上(a,b,c:-2 a,c,b:0 c,a,b:2) 
inline int ccwH(P a,P b,P c){
    b-=a;c-=a;
    if(cross(b,c)>EPS) return 1;
    if(cross(b,c)<-EPS) return -1;
    if(dot(b,c)<-EPS) return 2;
    if(norm(b)<norm(c)) return -2;
    return 0;
}


//+++++++++++++++射影+++++++++++++++++++++//
inline P project(const P &p,const Segment &s){
    V base=s.b-s.a;
    DD r=dot(p-s.a,base)/norm(base);
    return s.a+base*r;
}
inline P reflect(const P &p,const Segment &s){
    return p+(project(p,s)-p)*2.0;
}
/*++++++++++点との距離++++++++++++++++++*/
//点と直線の距離
inline DD dis(const P &p,const Line &l){return abs(cross(l.b-l.a,p-l.a))/abs(l.b-l.a);}
//点と線分の距離
inline DD disPS(const P &p,const Segment &s){
    if( dot(s.b-s.a,p-s.a)<0.0 ) return abs(p-s.a);
    if( dot(s.a-s.b,p-s.b)<0.0 ) return abs(p-s.b);
    return dis(p,s); //点と直線の距離
}


//+++++++++++++++線分と直線+++++++++++++++++//

//線分a-b,c-dは交差するか?
inline bool intersect(const P &a,const P &b,const P &c,const P &d){
    return(ccwH(a,b,c)*ccwH(a,b,d)<=0 && ccwH(c,d,a)*ccwH(c,d,b)<=0);
}
//線分s,tは交差するか？
inline bool intersect(const Segment &s,const Segment &t){
    return intersect(s.a,s.b,t.a,t.b);
}
//線分と線分の交点
//これをやる前にintersectで判定
inline P crossPoint(const Segment &s,const Segment &t){
    V base=t.b-t.a;
    DD d1=abs(cross(base,s.a-t.a));
    DD d2=abs(cross(base,s.b-t.a));
    DD r=d1/(d1+d2);
    return s.a+(s.b-s.a)*r;
}
//線分と線分の距離
inline DD dis(const Segment &s,const Segment t){
    if(intersect(s,t)) return 0.0;
    return min(min(disPS(t.a,s),disPS(t.b,s)),min(disPS(s.a,t),disPS(s.b,t)) );
}

//+++++++++++円++++++++++++++++//

//円cと直線lの交点
//abs(l,c.p)<c.r+EPSが必要
pair<P,P> crossPoint(const Line &l,const Circle &c){
    P pr=project(c.p,l);
    V e=(l.b-l.a)/(abs(l.b-l.a));
    DD base=sqrt(c.r*c.r-norm(pr-c.p));
    return make_pair(pr+e*base,pr-e*base);
}
//線分sと円cの交点
vector<P> crossPointSC(const Segment &s,const Circle &c){
    vector<P> ret;
    if(dis(c.p,s)>=c.r+EPS) return ret;
    auto p=crossPoint(s,c);
    if(dot(p.first-s.a,s.b-s.a)>0 && dot(p.first-s.b,s.a-s.b)>0) ret.push_back(p.first);
    if(dot(p.second-s.a,s.b-s.a)>0 && dot(p.second-s.b,s.a-s.b)>0) ret.push_back(p.second);
    if(xy(s.a,s.b)) sort(ret.begin(),ret.end(),xy);
    else sort(ret.rbegin(),ret.rend(),xy);
    return ret;
}

//共通接線の数
//離れている:4 外接:3 交わる:2 内接:1 内包:0
inline int intersect(const Circle &a,const Circle &b){
    DD d=abs(a.p-b.p);
    if(d>a.r+b.r+EPS) return 4;
    if(eq(d,a.r+b.r)) return 3;
    if(eq(d,abs(a.r-b.r))) return 1;
    if(d<abs(a.r-b.r)-EPS) return 0;
    return 2;
}

//円c1と円c2の交点
//これを使う前に交点があるかどうかを判定する
vector<P> crossPoint(const Circle &a,const Circle &b){
    vector<P> ret;
    if(abs(a.p-b.p)>a.r+b.r+EPS) return ret;
    DD d=abs(a.p-b.p);
    DD s=acos((a.r*a.r+d*d-b.r*b.r)/(2*a.r*d));
    DD t=arg(b.p-a.p);
    if(eq(s,0)) ret.emplace_back(a.p+polar(a.r,t+s));
    else ret.push_back(a.p+polar(a.r,t+s)),ret.push_back(a.p+polar(a.r,t-s));
    return ret;
}

//pがcの外にあるかの判定が必要
vector<P> TanLine(const P &p,const Circle &c){
    vector<P> ret;
    DD d=abs(p-c.p);
    if(d<=c.r-EPS) return ret;
    if(eq(d,c.r)){
        ret.push_back(p);
        return ret;
    } 
    return crossPoint(c,Circle(p,sqrt(d*d-c.r*c.r)));
}
//https://ei1333.github.io/luzhiled/snippets/geometry/template.html
//↑すごい。丸写し
//円c1,c2の共通接線
//接点をつないで線にしている(１個だけ追加するときに注意)
vector<Line> TanLine(Circle a,Circle b){
    vector<Line> ret;
    if(a.r<b.r) swap(a,b);
    DD g=abs(a.p-b.p);
    if(eq(g,0)) return ret;
    V u=(b.p-a.p)/g;
    V v=rotate(u,PI*0.5);
    for(DD s:{-1,1}){
        DD h=(a.r+s*b.r)/g;
        if(eq(1-h*h,0)){
            ret.emplace_back(a.p+u*a.r,a.p+(u+v)*a.r);
        }else if(1-h*h>0){
            V uu=u*h,vv=v*sqrt(1-h*h);
            ret.emplace_back(a.p+(uu+vv)*a.r,b.p-(uu+vv)*b.r*s);
            ret.emplace_back(a.p+(uu-vv)*a.r,b.p-(uu-vv)*b.r*s);
        }
    }
    return ret;
}

/*+++++++++++++++++++三角形+++++++++++++++++*/
//外心
//isParallel()を使って判定を忘れずに
P circumcenter(const P &a,const P &b,const P &c){
    DD ad=norm(b-c);
    DD bd=norm(c-a);
    DD cd=norm(a-b);
    P s=a*ad*(bd+cd-ad)+ b*bd*(cd+ad-bd)+ c*cd*(ad+bd-cd);
    DD t=ad*(bd+cd-ad)+ bd*(cd+ad-bd)+ cd*(ad+bd-cd);
    return s/t;
}

/*+++++++++++++++++++多角形+++++++++++++++++++*/
//IN:2 ON:1 OUT:0
//点がどの位置にあるか
int contains(const P &p,const Polygon &g){
    int n=(int)g.size();
    bool x=false;
    for(int i=0;i<n;i++){
        V a=g[i]-p,b=g[(i+1)%n]-p;
        if(eq(cross(a,b),0) && dot(a,b)<EPS) return 1;
        if(imag(a)>imag(b)) swap(a,b);
        if(imag(a)<EPS && EPS<imag(b) && cross(a,b)>EPS) x=!x;
    }
    return (x?2:0);
}
//凸性判定
bool isConvex(const Polygon &g){
    int n=(int)g.size();
    int flag=0;
    int t;
    for(int i=0;i<n;i++){
        V a(g[(i+1)%n]-g[i]),b(g[(i+2)%n]-g[i]);
        if(cross(a,b)>EPS) t=1;
        else if(cross(a,b)<-EPS) t=-1;
        else continue;
        if(flag==-t) return false;
        flag=t;
    }
    return true;
}

//凸包　アンドリューのアルゴリズム
//https://github.com/drken1215/algorithm/blob/master/Geometry/All.cpp←螺旋本より早そう
//j=1:返上の点を含まない　j=-1:含む
//反時計回りの多角形を返す
//sはソートされる
Polygon ConvexHull(Polygon &s,const int j){
    int sz=(int)s.size();
    if(sz<3) return s;
    sort(s.begin(),s.end(),yx);

    int n=0;
    Polygon res(2*sz);
    for(int i=0;i<sz;i++){
        while(n>=2 && cross(res[n-1]-res[n-2],s[i]-res[n-2])<EPS*j){
            n--;
        }
        res[n]=s[i];
        n++;
    }
    int t=n+1;
    for(int i=sz-2;i>=0;i--){
        while(n>=t && cross(res[n-1]-res[n-2],s[i]-res[n-2])<EPS*j){
            n--;
        }
        res[n]=s[i];
        n++;
    }
    res.resize(n-1);
    return res;
}

//符号付き面積
//反時計回りの図形なら正
//https://imagingsolution.net/math/calc_n_point_area/
DD Area(const Polygon &g){
    DD ret=0.0;
    int n=(int)g.size();
    for(int i=0;i<n;i++){
        ret+=cross(g[i],g[(i+1)%n]);
    }
    return ret/2.0L;
}

//反時計回り
//理解が浅い←大体分かった（本当か？）
DD Diameter(Polygon g){
    g=ConvexHull(g,1);
    int gz=g.size();
    int m=0,M=0;
    for(int i=1;i<gz;i++){
        if(imag(g[i])<imag(g[m])) m=i;
        if(imag(g[i])>imag(g[M])) M=i;
    }
    DD ret=0;
    int sm=m,sM=M;
    while(m!=sM || M!=sm){
        ret=max(ret,norm(g[m]-g[M]));
        if(cross(g[(m+1)%gz]-g[m],g[(M+1)%gz]-g[M])<0) m=(m+1)%gz;
        else M=(M+1)%gz;
    }
    return sqrt(ret);
}

//凸多角形gをlで切断
//l.p1-l.p2の左側
//gは反時計回り→反時計回りで返す
//時計回り→時計回り
Polygon ConvexCut(const Polygon &g,const Line &l){
    Polygon ret;
    int gz=(int)g.size();
    for(int i=0;i<gz;i++){
        P now=g[i],next=g[(i+1)%gz];
        if(ccw(l.a,l.b,now)>=0) ret.push_back(now);
        if(ccw(l.a,l.b,now)*ccw(l.a,l.b,next)<0){
            ret.push_back(crossPoint(Line(now,next),l));
        }
    }
    return ret;
}

inline DD calc(const P &a,const P &b,const DD &r,const bool triangle){
    if(triangle) return cross(a,b);
    else return r*r*arg(b/a);
}

DD calcArea(const DD &r,const P &a,const P &b){
    if(eq(abs(a-b),0)) return 0;
    bool ina=abs(a)<r+EPS;
    bool inb=abs(b)<r+EPS;
    if(ina && inb) return cross(a,b);
    auto cr=crossPointSC(Segment(a,b),Circle((0,0),r));
    if(cr.empty()) return calc(a,b,r,false);
    auto s=cr[0],t=cr.back();
    return calc(s,t,r,true)+calc(a,s,r,ina)+calc(t,b,r,inb);
}

//円と多角形の共通部分の面積
//http://drken1215.hatenablog.com/entry/2020/02/02/091000
DD Area(const Circle &c,const Polygon &g){
    DD ret=0.0;
    int gz=g.size();
    if(gz<3) return ret;
    for(int i=0;i<gz;i++){
        P a=g[i]-c.p,b=g[(i+1)%gz]-c.p;
        ret+=calcArea(c.r,g[i]-c.p,g[(i+1)%gz]-c.p);
    }
    return ret/2.0;
}

//++++なんか凄いの+++++++++++++++

//最近点対
DD RecClosetPair(Polygon::iterator it,const int n){
    if(n<=1) return INF;
    int m=n/2;
    DD x=real(it[m]);
    DD d=min(RecClosetPair(it,m),RecClosetPair(it+m,n-m));
    inplace_merge(it,it+m,it+n,yx);
    Polygon v;
    for(int i=0;i<n;i++){
        if(abs(real(it[i])-x)>=d) continue;
        for(int j=0;j<v.size();j++){
            DD dy=imag(it[i])-imag(v[v.size()-1-j]);
            if(dy>=d) break;
            DD dx=real(it[i])-real(v[v.size()-1-j]);
            d=min(d,sqrt(dx*dx+dy*dy));
        }
        v.push_back(it[i]);
    }
    return d;
}

DD ClosetPair(Polygon g){
    sort(g.begin(),g.end(),xy);
    return RecClosetPair(g.begin(),g.size());
}
```
座圧<br>
自分以上の値が入っているindexを返す(なかったらサイズの大きさを返す)<br>
```C++
sort(C.begin(),C.end());
C.erase(unique(C.begin(),C.end()),C.end());
idx=lower_bound(C.begin(),C.end(),value)-C.begin();
```
さいころ<br>
```C++
//up(上),down(下),front(前),back(後ろ),right(右),left(左)
enum FACE{UP,DOWN,FRONT,BACK,RIGHT,LEFT};
template<typename T>
struct Dice{
    T var[6];
    T& operator[](FACE f){return var[f];}

    void rollR(){roll(UP,LEFT,DOWN,RIGHT);}
    void rollL(){roll(UP,RIGHT,DOWN,LEFT);}
    void rollU(){roll(UP,FRONT,DOWN,BACK);}
    void rollD(){roll(UP,BACK,DOWN,FRONT);}
    void rollT(){roll(FRONT,RIGHT,BACK,LEFT);}
    void rollH(){roll(FRONT,LEFT,BACK,RIGHT);}
    void roll(FACE a,FACE b,FACE c,FACE d){
        int tmp=var[a];
        var[a]=var[b];
        var[b]=var[c];
        var[c]=var[d];
        var[d]=tmp;
    }
    bool operator==(const Dice &d)const noexcept{
        for(int i=0;i<6;i++){
            if(var[i]!=d.var[i]) return false;
        }
        return true;
    }

};

template<typename T>
struct allDice{
    using ptt=pair<T,T>;
    map<ptt,int> M;
    vector<Dice<T>> V;

    allDice(Dice<T> d){
        int cnt=0;
        V.resize(24);
        for(int k=0;k<6;(k&1?d.rollR():d.rollD()),k++){
            for(int i=0;i<4;d.rollT(),i++,cnt++){
                V[cnt]=d;
                M[ptt(d[UP],d[FRONT])]=cnt;
            }
        }
    }
    Dice<T> operator[](int idx){return V[idx];};

    Dice<T> find(T up,T front){return V[ M[ptt(up,front)] ];}

    Dice<T> find(FACE f,T a,FACE g,T b){
        for(int i=0;i<24;i++){
            if(V[i][f]==a && V[i][g]==b) return V[i];
        }
    }

    int id(Dice<T> &d){return M[ptt(d[UP],d[FRONT])];}

};

```