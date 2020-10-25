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