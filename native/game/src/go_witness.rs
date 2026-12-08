//! Concrete finite witnesses for the Agda GoAttackRule and GoFixedVitalPair
//! carriers. Validation only: the production rules and group cache remain
//! in go.rs. Coordinates are row-major, n=2..19.
use crate::go::{Color,Go,PassAlive};
use std::collections::{BTreeSet,VecDeque};
#[derive(Clone,Copy,Debug,PartialEq,Eq)]
pub enum Cell{Empty,Black,White}
impl From<Option<Color>> for Cell{
    fn from(c:Option<Color>)->Self{match c{None=>Self::Empty,Some(Color::Black)=>Self::Black,Some(Color::White)=>Self::White}}
}
#[derive(Clone,Copy,Debug,PartialEq,Eq)]
pub enum PointDelta{Unchanged(Cell),BlackPlaced,WhitePlaced,BlackCaptured,WhiteCaptured}
impl PointDelta{
    fn cells(self)->(Cell,Cell){use Cell::*;match self{
        Self::Unchanged(c)=>(c,c),Self::BlackPlaced=>(Empty,Black),Self::WhitePlaced=>(Empty,White),
        Self::BlackCaptured=>(Black,Empty),Self::WhiteCaptured=>(White,Empty)
    }}
    fn between(a:Cell,b:Cell)->Option<Self>{use Cell::*;Some(match(a,b){
        (a,b) if a==b=>Self::Unchanged(a),(Empty,Black)=>Self::BlackPlaced,(Empty,White)=>Self::WhitePlaced,
        (Black,Empty)=>Self::BlackCaptured,(White,Empty)=>Self::WhiteCaptured,_=>return None
    })}
}
fn adj(n:usize,p:usize)->impl Iterator<Item=usize>{
    let (x,y)=(p%n,p/n);
    [x.checked_sub(1).map(|q|y*n+q),(x+1<n).then_some(y*n+x+1),
     y.checked_sub(1).map(|q|q*n+x),(y+1<n).then_some((y+1)*n+x)].into_iter().flatten()
}
fn cells(s:&Go)->Vec<Cell>{(0..s.size()*s.size()).map(|p|s.at(p).into()).collect()}
fn tree(n:usize,root:usize,allowed:impl Fn(usize)->bool)->Vec<(usize,usize)>{
    let mut out=vec![(root,root)];let mut seen=BTreeSet::from([root]);let mut q=VecDeque::from([root]);
    while let Some(p)=q.pop_front(){for x in adj(n,p){if allowed(x)&&seen.insert(x){out.push((x,p));q.push_back(x);}}}
    out
}
fn path(t:&[(usize,usize)],to:usize)->Option<Vec<usize>>{
    let mut out=vec![to];let mut p=to;
    for _ in 0..t.len(){let &(_,parent)=t.iter().find(|(q,_)|*q==p)?;
        if parent==p{out.reverse();return Some(out);}
        out.push(parent);p=parent;
    }None
}
/// Explicit pre-placement and post-removal cells, exclusive point delta,
/// and a path from the attacking stone to a post-removal liberty.
/// Superko/terminal admission remains attached to the opaque native receipt;
/// this object checks local rule facts, not independent history admission.
#[derive(Clone,Debug,PartialEq,Eq)]
pub struct AttackWitness{
    pub n:usize,pub mover:Color,pub hit:usize,pub before:Vec<Cell>,
    pub placed:Vec<Cell>,pub after:Vec<Cell>,pub delta:Vec<PointDelta>,
    pub removed:Vec<usize>,pub invader_path:Vec<usize>,pub liberty:usize,
}
impl AttackWitness{
    pub(crate) fn build(before:&Go,after:&Go,hit:usize,dirty:&[usize])->Option<Self>{
        let n=before.size();if after.size()!=n||hit>=n*n{return None;}
        let mover=before.turn();let invader=Cell::from(Some(mover));
        let a=cells(before);let b=cells(after);let mut placed=a.clone();placed[hit]=invader;
        let delta=a.iter().zip(&b).map(|(&x,&y)|PointDelta::between(x,y)).collect::<Option<Vec<_>>>()?;
        let removed=dirty.iter().copied().filter(|&p|p!=hit).collect();
        let t=tree(n,hit,|p|b[p]==invader);
        let (p,liberty)=t.iter().find_map(|(p,_)|adj(n,*p).find(|&q|b[q]==Cell::Empty).map(|q|(*p,q)))?;
        let w=Self{n,mover,hit,before:a,placed,after:b,delta,removed,invader_path:path(&t,p)?,liberty};
        (w.verify()&&w.changed_points()==dirty).then_some(w)
    }
    pub fn changed_points(&self)->Vec<usize>{self.delta.iter().enumerate().filter_map(|(p,d)|
        (!matches!(d,PointDelta::Unchanged(_))).then_some(p)).collect()}
    pub fn verify(&self)->bool{
        use Cell::*;
        let n=self.n;if !(2..=19).contains(&n){return false;}let m=n*n;
        if self.hit>=m||self.liberty>=m||[self.before.len(),self.placed.len(),self.after.len(),self.delta.len()].iter().any(|&l|l!=m){return false;}
        let invader=Cell::from(Some(self.mover));let owner=if invader==Black{White}else{Black};
        let removed:BTreeSet<_>=self.removed.iter().copied().collect();
        if removed.len()!=self.removed.len()||removed.iter().any(|&p|p>=m||p==self.hit){return false;}
        if self.before[self.hit]!=Empty||self.placed[self.hit]!=invader||self.after[self.hit]!=invader{return false;}
        for p in 0..m{
            if p!=self.hit&&self.placed[p]!=self.before[p]{return false;}
            if self.delta[p].cells()!=(self.before[p],self.after[p]){return false;}
            if removed.contains(&p){
                if self.placed[p]!=owner||self.after[p]!=Empty{return false;}
                // The entire adjacent owner component is removed, and
                // no removed point has any liberty before removal.
                if adj(n,p).any(|q|self.placed[q]==Empty||
                    (self.placed[q]==owner&&!removed.contains(&q))){return false;}
            }else if self.after[p]!=self.placed[p]{return false;}
        }
        // Completeness: every remaining owner chain has a pre-removal
        // liberty. This also catches omitted zero-liberty groups.
        let mut seen=BTreeSet::new();
        for p in 0..m{if self.placed[p]==owner&&!removed.contains(&p)&&!seen.contains(&p){
            let t=tree(n,p,|q|self.placed[q]==owner);
            if !t.iter().any(|(q,_)|adj(n,*q).any(|i|self.placed[i]==Empty)){return false;}
            seen.extend(t.into_iter().map(|(q,_)|q));
        }}
        self.invader_path.first()==Some(&self.hit)&&
            self.invader_path.iter().all(|&p|p<m&&self.after[p]==invader)&&
            self.invader_path.windows(2).all(|p|adj(n,p[0]).any(|q|q==p[1]))&&
            self.after[self.liberty]==Empty&&
            self.invader_path.last().is_some_and(|&p|adj(n,p).any(|q|q==self.liberty))
    }
}
/// A spanning tree on each complete chain, with two different region
/// indices and an explicit adjacent chain member for EVERY region cell.
#[derive(Clone,Debug,PartialEq,Eq)]
pub struct VitalWitness{pub region:usize,pub incidence:Vec<(usize,usize)>}
#[derive(Clone,Debug,PartialEq,Eq)]
pub struct ChainWitness{pub tree:Vec<(usize,usize)>,pub vital:[VitalWitness;2]}
#[derive(Clone,Debug,PartialEq,Eq)]
pub struct LifeWitness{pub n:usize,pub colour:Color,pub regions:Vec<Vec<usize>>,pub chains:Vec<ChainWitness>}
impl LifeWitness{
    pub(crate) fn build(s:&Go,c:&PassAlive,colour:Color)->Option<Self>{
        if !c.recheck(s){return None;}
        let n=s.size();let regions=c.regions();let mut left:BTreeSet<_>=c.stones().into_iter().collect();let mut chains=vec![];
        while let Some(&root)=left.first(){
            let t=tree(n,root,|p|s.at(p)==Some(colour));
            let support:BTreeSet<_>=t.iter().map(|(p,_)|*p).collect();
            if !support.is_subset(&left){return None;}
            left=left.difference(&support).copied().collect();
            let mut vital=regions.iter().enumerate().filter_map(|(i,r)|{
                let incidence=r.iter().map(|&q|adj(n,q).find(|p|support.contains(p)).map(|p|(q,p))).collect::<Option<Vec<_>>>()?;
                Some(VitalWitness{region:i,incidence})
            });
            chains.push(ChainWitness{tree:t,vital:[vital.next()?,vital.next()?]});
        }
        let w=Self{n,colour,regions,chains};
        w.verify(s).then_some(w)
    }
    pub fn verify(&self,s:&Go)->bool{
        let n=self.n;if n!=s.size()||!(2..=19).contains(&n){return false;}let m=n*n;
        let mut owner=BTreeSet::new();let mut supports=vec![];
        for c in &self.chains{
            let Some(&(root,parent))=c.tree.first()else{return false;};
            if root!=parent{return false;}let mut support=BTreeSet::new();
            for (i,&(p,parent)) in c.tree.iter().enumerate(){
                if p>=m||s.at(p)!=Some(self.colour)||!owner.insert(p){return false;}
                if i>0&&(!support.contains(&parent)||!adj(n,p).any(|q|q==parent)){return false;}
                support.insert(p);
            }
            if support.iter().any(|&p|adj(n,p).any(|q|s.at(q)==Some(self.colour)&&!support.contains(&q))){return false;}
            supports.push(support);
        }
        let mut region_cells=BTreeSet::new();
        for r in &self.regions{
            if r.is_empty()||r.iter().any(|&p|p>=m||s.at(p).is_some()||!region_cells.insert(p)){return false;}
            let set:BTreeSet<_>=r.iter().copied().collect();
            if tree(n,r[0],|p|set.contains(&p)).len()!=set.len(){return false;}
            if set.iter().any(|&p|adj(n,p).any(|q|!set.contains(&q)&&!owner.contains(&q))){return false;}
        }
        for (c,support) in self.chains.iter().zip(&supports){
            if c.vital[0].region==c.vital[1].region{return false;}
            for v in &c.vital{
                let Some(r)=self.regions.get(v.region)else{return false;};
                if v.incidence.len()!=r.len()||v.incidence.iter().zip(r).any(|(&(q,p),&x)|
                    q!=x||!support.contains(&p)||!adj(n,p).any(|y|y==q)){return false;}
            }
        }
        true
    }
    /// Derive a path from ANY retained point to a vital-region neighbour
    /// using the tree, not another board flood. The caller chooses q.
    pub fn vital_path(&self,root:usize,region:usize,q:usize)->Option<Vec<usize>>{
        let c=self.chains.iter().find(|c|c.tree.iter().any(|(p,_)|*p==root))?;
        let v=c.vital.iter().find(|v|v.region==region)?;
        let &(_,p)=v.incidence.iter().find(|(x,_)|*x==q)?;
        let a=path(&c.tree,root)?;let b=path(&c.tree,p)?;
        let common=a.iter().zip(&b).take_while(|(x,y)|x==y).count();if common==0{return None;}
        Some(a[common-1..].iter().rev().chain(&b[common..]).copied().collect())
    }
}
