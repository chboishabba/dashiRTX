//! Checked exact source-parameter convex clipping. Classical
//! Sutherland-Hodgman halfspace clipping; homogeneous integer points
//! avoid a floating divide and never divide by the projected Jacobian.
//! Arithmetic overflow is an explicit fallback, not a clamped result.
use super::Triangle;
type H=[i128;3]; // u/w,v/w; w>0
type Line=[i128;3]; // A*u+B*v+C*w >= 0

fn gcd(mut a:u128,mut b:u128)->u128{
    while b!=0{let r=a%b;a=b;b=r;}a
}
fn normalize(mut p:H)->Option<H>{
    if p[2]<=0{return None}
    let d=gcd(gcd(p[0].unsigned_abs(),p[1].unsigned_abs()),p[2] as u128) as i128;
    for x in &mut p{*x/=d;}Some(p)
}
fn side(p:H,l:Line)->Option<i128>{
    l[0].checked_mul(p[0])?.checked_add(l[1].checked_mul(p[1])?)?
        .checked_add(l[2].checked_mul(p[2])?)
}
fn intersect(p:H,q:H,a:i128,b:i128)->Option<H>{
    // Strict opposite signs. Interpolate in homogeneous coordinates;
    // denominators are already part of the line evaluations.
    let (a,b)=(a.checked_abs()?,b.checked_abs()?);
    let d=gcd(a as u128,b as u128) as i128;
    let (a,b)=(a/d,b/d);
    let mut r=[0;3];
    for k in 0..3{r[k]=p[k].checked_mul(b)?.checked_add(q[k].checked_mul(a)?)?;}
    normalize(r)
}
fn cut(poly:Vec<H>,l:Line,work:&mut usize)->Option<Vec<H>>{
    if poly.is_empty(){return Some(poly)}
    let mut out=Vec::with_capacity(8);
    let mut p=*poly.last()?;let mut a=side(p,l)?;
    for q in poly{
        *work+=1;
        let b=side(q,l)?;
        if (a<0&&b>0)||(a>0&&b<0){out.push(intersect(p,q,a,b)?);}
        if b>=0{out.push(q);}
        p=q;a=b;
    }
    // Intersection of 3+4 halfplanes has at most 7 distinct vertices.
    if out.len()>7{return None}
    Some(out)
}
fn fraction(n:i128,d:i128)->Option<(i128,i128)>{
    if d<=0{return None}
    let g=gcd(n.unsigned_abs(),d as u128) as i128;
    Some((n/g,d/g))
}
fn add(a:(i128,i128),b:(i128,i128))->Option<(i128,i128)>{
    let g=gcd(a.1 as u128,b.1 as u128) as i128;
    let u=b.1/g;let v=a.1/g;
    fraction(a.0.checked_mul(u)?.checked_add(b.0.checked_mul(v)?)?,
        a.1.checked_mul(u)?)
}
/// Twice the source polygon area (the unit source triangle has area
/// 1/2), hence normalized mass in [0,1]. Constant affine coordinates
/// need the literal half-open rule: a whole triangle may lie on an edge.
/// Nonconstant equality sets have zero source area.
pub(super) fn area(p:Triangle,rect:[[i128;2];2],work:&mut usize)->Option<(i128,i128)>{
    let mut poly=vec![[0,0,1],[1,0,1],[0,1,1]];
    for k in 0..2{
        let [l,h]=rect[k];if l>=h{return Some((0,1))}
        let a=p[0][k];let x=p[1][k].checked_sub(a)?;let y=p[2][k].checked_sub(a)?;
        *work+=1;
        if x==0&&y==0{
            if a<l||a>=h{return Some((0,1))}
            continue
        }
        poly=cut(poly,[x,y,a.checked_sub(l)?],work)?;
        poly=cut(poly,[x.checked_neg()?,y.checked_neg()?,h.checked_sub(a)?],work)?;
        if poly.is_empty(){return Some((0,1))}
    }
    if poly.len()<3{return Some((0,1))}
    let mut sum=(0,1);
    for k in 0..poly.len(){
        *work+=1;
        let a=poly[k];let b=poly[(k+1)%poly.len()];
        let n=a[0].checked_mul(b[1])?.checked_sub(a[1].checked_mul(b[0])?)?;
        sum=add(sum,fraction(n,a[2].checked_mul(b[2])?)?)?;
    }
    let n=sum.0.checked_abs()?;
    if n>sum.1{return None}
    Some((n,sum.1))
}
fn rounded(a:(i128,i128),scale:u128)->Option<[u128;2]>{
    let d=a.1 as u128;let g=gcd(d,scale);
    let n=(a.0 as u128).checked_mul(scale/g)?;let d=d/g;
    Some([n/d,n/d+if n%d==0{0}else{1}])
}
/// Erode/dilate against the SAME source measure; round only the final
/// exact normalized area. If either endpoint overflows, use the full
/// dyadic fallback, never mix incompatible partial clip results.
pub(super) fn bounds(p:Triangle,e:i128,rect:[[i128;2];2],scale:u128,work:&mut usize)->Option<[u128;2]>{
    let inner=rect.map(|[a,b]|[a+e,b-e]);
    let outer=rect.map(|[a,b]|[a-e,b+e]);
    let lo=rounded(area(p,inner,work)?,scale)?;
    if e==0{return Some(lo)}
    let hi=rounded(area(p,outer,work)?,scale)?;
    Some([lo[0],hi[1]])
}
#[cfg(test)]
mod tests{
    use super::*;
    #[test]fn collapsed_and_half_triangle(){
        let mut w=0;
        assert_eq!(bounds([[0,0],[4,0],[0,4]],0,[[0,2],[0,4]],256,&mut w),Some([192,192]));
        assert_eq!(bounds([[1,1];3],0,[[0,1],[0,2]],256,&mut w),Some([0,0]));
        assert_eq!(bounds([[1,1];3],0,[[1,2],[1,2]],256,&mut w),Some([256,256]));
        assert_eq!(bounds([[0,0],[4,0],[0,4]],1,[[1,3],[0,5]],256,&mut w).unwrap()[0],0);
    }
}
