//! Retained source-owned 3x3 spatial hierarchy for endpoint pull.
//! Each node has complete disjoint source coverage; hulls can overlap
//! in detector space without double-counting source measure.
use super::{Facet,R,SNELL_Q};
use std::collections::BTreeSet;

#[derive(Clone,Copy,Debug)]
pub(super) struct Summary{
    pub lo:[i128;2],pub hi:[i128;2],pub t:[u128;2],pub count:u128,
}
impl Summary{
    fn from(f:Facet)->Self{
        let mut lo=[0;2];let mut hi=[0;2];
        for k in 0..2{
            lo[k]=f.p.iter().map(|v|v[k]).min().unwrap()-f.e;
            hi[k]=f.p.iter().map(|v|v[k]).max().unwrap()+f.e;
        }
        Self{lo,hi,t:f.t,count:1}
    }
    fn merge(mut self,b:Self)->Self{
        for k in 0..2{self.lo[k]=self.lo[k].min(b.lo[k]);self.hi[k]=self.hi[k].max(b.hi[k]);self.t[k]+=b.t[k];}
        self.count+=b.count;self
    }
    /// Conditional smooth residual expands support and transmission
    /// on the same source cover. Full inclusion uses a sound summed
    /// interval even if some individual transmissions clip at 0/1.
    pub fn expanded(mut self,err:i128,trans:u128)->Self{
        for k in 0..2{self.lo[k]-=err;self.hi[k]+=err;}
        self.t=[self.t[0].saturating_sub(self.count*trans),
            (self.t[1]+self.count*trans).min(self.count*SNELL_Q)];self
    }
    pub fn outside(self,r:[[i128;2];2])->bool{
        (0..2).any(|k|self.hi[k]<r[k][0]||self.lo[k]>=r[k][1])
    }
    pub fn inside(self,r:[[i128;2];2])->bool{
        (0..2).all(|k|self.lo[k]>=r[k][0]&&self.hi[k]<r[k][1])
    }
}
#[derive(Debug)]
pub(super) struct Node{
    pub sum:Summary,pub children:Vec<usize>,pub cell:Option<usize>,parent:Option<usize>,
}
#[derive(Debug)]
pub(super) struct Tree{
    pub nodes:Vec<Node>,pub root:usize,leaf:Vec<usize>,
}
impl Tree{
    pub fn new(n:usize,facets:&[Facet])->Self{
        let mut s=Self{nodes:vec![],root:0,leaf:vec![0;n*n]};
        s.root=s.build(n,0,n,0,n,facets);s
    }
    fn build(&mut self,n:usize,x0:usize,x1:usize,y0:usize,y1:usize,f:&[Facet])->usize{
        let mut children=Vec::new();
        let cell=if x1-x0==1&&y1-y0==1{Some(y0*n+x0)}else{None};
        if cell.is_none(){
            let nx=(x1-x0).min(3);let ny=(y1-y0).min(3);
            for y in 0..ny{for x in 0..nx{
                children.push(self.build(n,x0+x*(x1-x0)/nx,x0+(x+1)*(x1-x0)/nx,
                    y0+y*(y1-y0)/ny,y0+(y+1)*(y1-y0)/ny,f));
            }}
        }
        let sum=if let Some(i)=cell{Summary::from(f[2*i]).merge(Summary::from(f[2*i+1]))}
            else{children.iter().map(|&i|self.nodes[i].sum).reduce(Summary::merge).unwrap()};
        let id=self.nodes.len();
        for &i in &children{self.nodes[i].parent=Some(id);}
        self.nodes.push(Node{sum,children,cell,parent:None});
        if let Some(i)=cell{self.leaf[i]=id;}id
    }
    /// Postorder IDs ensure children refresh before their ancestors.
    /// No full tree scan; discovery visits and unique refreshes counted.
    pub fn affected(&self,ids:impl Iterator<Item=usize>,budget:usize)->R<(BTreeSet<usize>,usize)>{
        let mut dirty=BTreeSet::new();let mut visits=0;
        for i in ids{
            let mut p=Some(self.leaf[i/2]);
            while let Some(j)=p{
                visits+=1;if visits>budget{return Err("plane region discovery budget")}
                if !dirty.insert(j){break}
                p=self.nodes[j].parent;
            }
        }
        Ok((dirty,visits))
    }
    pub fn refresh(&mut self,dirty:BTreeSet<usize>,f:&[Facet]){
        for j in dirty{
            let v=&self.nodes[j];
            let sum=if let Some(i)=v.cell{Summary::from(f[2*i]).merge(Summary::from(f[2*i+1]))}
            else{v.children.iter().map(|&i|self.nodes[i].sum).reduce(Summary::merge).unwrap()};
            self.nodes[j].sum=sum;
        }
    }
}
