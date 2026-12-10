#!/usr/bin/env python3
"""Local, offline D0–D3 qualification. No CI, installer, or GPU side effects."""
import argparse
import json
import os
from pathlib import Path
import re
import shutil
import signal
import subprocess
import sys
import tempfile
import time
import unittest

PHASES = ('focused', 'defocus', 'shift', 'moving', 'static')


def rows(log, prefix):
    result = {}
    for line in log.splitlines():
        if not line.startswith(prefix + ' '):
            continue
        parts = line[len(prefix)+1:].split()
        if not parts:
            continue
        key = parts[0]
        if key in result:
            raise ValueError('duplicate evidence: ' + prefix + ' ' + key)
        result[key] = {k: int(v) for k, v in re.findall(r'\b([a-z_]+)=(\d+)\b', ' '.join(parts[1:]))}
    return result


def camera_gates(log, pixels=676):
    admission = rows(log, 'gate camera')
    scalar = rows(log, 'gate scalar')
    replay = rows(log, 'gate replay')
    static = rows(log, 'gate static').get('camera', {})
    d1 = d2 = d3 = True
    details = {}
    for phase in PHASES:
        a = admission.get(phase, {})
        keys = ('positive', 'positive_admitted', 'uncertain', 'uncertain_admitted', 'dark', 'dark_admitted')
        valid = all(k in a for k in keys)
        if valid:
            valid = (a['positive'] + a['uncertain'] + a['dark'] == pixels and
                     all(0 <= a[k+'_admitted'] <= a[k] for k in ('positive', 'uncertain', 'dark')))
        nonempty = valid and a['positive_admitted'] > 0
        # Count uncertain illumination conservatively in the denominator.
        target = nonempty and 10*a['positive_admitted'] >= 9*(a['positive']+a['uncertain'])
        sc = scalar.get(phase, {})
        exact = (sc.get('pixels') == pixels and sc.get('demands', 0) > 0 and
                 replay.get(phase, {}).get('exact') == 1)
        d1 &= bool(nonempty); d2 &= bool(target); d3 &= bool(exact)
        details[phase] = {'counts': a, 'nonempty': bool(nonempty), 'target': bool(target), 'exact_replay_scalar': exact}
    restore = (replay.get('precision_restore', {}).get('exact') == 1 and
               scalar.get('precision_restore', {}).get('pixels') == pixels and
               scalar.get('precision_restore', {}).get('demands', 0) > 0)
    zero = all(static.get(k) == 0 for k in ('queries', 'copies', 'samples', 'facets'))
    return {'D1': d1, 'D2': d2, 'D3': d3 and restore and zero,
            'precision_restore': restore, 'zero_static': zero, 'phases': details}


def ppm(path):
    # The two native writers emit exactly this three-line P6 header.
    with path.open('rb') as f:
        if f.readline() != b'P6\n':
            raise ValueError('not native P6: ' + str(path))
        w, h = map(int, f.readline().split())
        if not 0 < w <= 4096 or not 0 < h <= 4096 or f.readline() != b'255\n':
            raise ValueError('invalid native P6 header')
        data = f.read(3*w*h+1)
        if len(data) != 3*w*h:
            raise ValueError('wrong P6 payload length')
    return w, h, data


def room_gates(log, out):
    r = rows(log, 'gate room')
    replay = r.get('replay', {})
    counts = {}
    masks = {}
    for name in ('00_coarse', '01_refined', '02_moved', '03_moved_cold'):
        w,h,data = ppm(out / (name+'_status.ppm'))
        cw,ch,colour = ppm(out / (name+'_admitted.ppm'))
        if (w,h) != (cw,ch): raise ValueError('room image extent mismatch')
        colours = {b'\xff\xff\xff': 'admitted', b'\xff\xaa\x00': 'spectral',
                   b'\xff\x00\xff': 'geometry', b'PPP': 'escape'}
        c = dict.fromkeys(colours.values(), 0)
        for i in range(0, len(data), 3):
            status = colours.get(data[i:i+3])
            if status is None: raise ValueError('unknown room status colour')
            c[status] += 1
        counts[name] = c; masks[name] = (w,h,data,colour)
    ref = counts['01_refined']; moved = counts['02_moved']; cold = counts['03_moved_cold']
    d1 = ref['admitted'] > 0 and moved['admitted'] > 0
    # Resolved geometry surface denominator, as in the room roadmap.
    d2 = all(c['admitted'] > 0 and 10*c['admitted'] >= 9*(c['admitted']+c['spectral']) for c in (ref,moved,cold))
    fields = ('warm','cold','common','coverage_mismatch','tile_warm','tile_cold','tile_common','tile_coverage_mismatch')
    matched = (all(k in replay for k in fields) and
               replay['warm'] == replay['cold'] == replay['common'] == moved['admitted'] == cold['admitted'] > 0 and
               replay['tile_warm'] == replay['tile_cold'] == replay['tile_common'] > 0 and
               replay['coverage_mismatch'] == replay['tile_coverage_mismatch'] == 0)
    a,b = masks['02_moved'], masks['03_moved_cold']
    same_surface = a[:2] == b[:2] and all((a[2][i:i+3] == b'\xff'*3) == (b[2][i:i+3] == b'\xff'*3) and
        (a[2][i:i+3] != b'\xff'*3 or a[3][i:i+3] == b[3][i:i+3]) for i in range(0,len(a[2]),3))
    static = (r.get('static',{}).get('exact') == 1 and
              ppm(out/'01_refined_tiles_admitted.ppm') == ppm(out/'01_static_replay_tiles_admitted.ppm') and
              ppm(out/'01_refined_tiles_status.ppm') == ppm(out/'01_static_replay_tiles_status.ppm'))
    return {'D1':d1,'D2':d2,'D3':bool(matched and same_surface and static),
            'counts':counts,'matched_coverage':bool(matched and same_surface),'static':static,'replay':replay}


def camera_images(out, report):
    names = {'focused':'focused', 'defocus':'defocused', 'shift':'shifted', 'moving':'moving', 'static':'static'}
    for phase,name in names.items():
        w,h,data = ppm(out/(name+'_admission.ppm'))
        cw,ch,colour = ppm(out/(name+'_colour.ppm'))
        if (w,h)!=(26,26) or (cw,ch)!=(w,h): raise ValueError('camera image extent')
        a = report['phases'][phase]['counts']
        total = 0
        for i in range(0,len(data),3):
            code = data[i:i+3]
            if code == b'\xff'*3: total += 1
            elif code != b'\x00'*3 or colour[i:i+3] != b'\xff\x00\xff':
                raise ValueError('camera admission/placeholder mismatch')
        if total != sum(a[k] for k in ('positive_admitted','uncertain_admitted','dark_admitted')):
            raise ValueError('camera log/image admission mismatch')
    for suffix in ('admission','colour'):
        if ppm(out/('moving_'+suffix+'.ppm')) != ppm(out/('static_'+suffix+'.ppm')):
            raise ValueError('camera static image mismatch')


def stage(name, cmd, cwd, out, timeout):
    log = out/(name+'.log')
    start = time.monotonic()
    measure = Path('/usr/bin/time')
    rss = out/(name+'.resources')
    actual = [str(measure),'-v','-o',str(rss),'--',*cmd] if measure.is_file() else cmd
    with log.open('wb') as f:
        try:
            p = subprocess.Popen(actual, cwd=cwd, stdout=f, stderr=subprocess.STDOUT, start_new_session=True)
        except OSError as e:
            f.write(str(e).encode()); return {'status':'blocked','command':cmd,'log':str(log),'reason':str(e)}
        try:
            rc = p.wait(timeout=timeout); status = 'pass' if rc == 0 else 'fail'
        except subprocess.TimeoutExpired:
            os.killpg(p.pid, signal.SIGKILL); p.wait(); rc = p.returncode; status = 'timeout'
    return {'status':status,'exit':rc,'seconds':round(time.monotonic()-start,3),'command':cmd,'log':str(log),
            'resource_log':str(rss) if rss.exists() else None}


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--out',type=Path,required=True,help='New output directory; never reuse stale evidence')
    ap.add_argument('--timeout',type=int,default=90,help='Per-stage seconds, including compilation')
    args=ap.parse_args()
    if args.timeout < 1: ap.error('timeout must be positive')
    root=Path(__file__).resolve().parents[1]; out=args.out.resolve(); out.mkdir(parents=True,exist_ok=False)
    report={'stages':{},'gates':{k:'not_run' for k in ('D0','D1','D2','D3')}}
    def save():
        tmp=out/'report.tmp';tmp.write_text(json.dumps(report,indent=2)+'\n');tmp.replace(out/'report.json')
    def git(path):
        try:
            return {'head':subprocess.check_output(['git','rev-parse','HEAD'],cwd=path,text=True,timeout=5).strip(),
                'dirty':subprocess.check_output(['git','status','--porcelain'],cwd=path,text=True,timeout=5).splitlines()}
        except (OSError,subprocess.SubprocessError):return None
    report['rtx']=git(root);report['core']=git(root.parent/'dashiCORE');save()
    if not shutil.which('cargo') or not shutil.which('rustc'):
        report['gates']['D0']='blocked';report['blocker']='cargo/rustc unavailable';save();return 2
    report['toolchain']={k:subprocess.check_output([k,'--version'],text=True,timeout=5).strip() for k in ('cargo','rustc')};save()
    native=str(root/'native/Cargo.toml'); room=str(root/'native/integration/dashicore/Cargo.toml')
    base=['cargo','--offline'];release=['--release','--manifest-path']
    def run(name,cmd):
        r=stage(name,cmd,root,out,args.timeout);report['stages'][name]=r;save();return r['status']=='pass'
    # Each stage has its own timeout and atomic report checkpoint. Cargo
    # can reuse its normal local build cache on a fresh qualification run.
    standalone=run('native_build',base+['test',*release,native,'--no-run','--all-targets'])
    tests=standalone and run('native_tests',base+['test',*release,native,'--lib','--tests'])
    camera=standalone and run('camera',base+['run',*release,native,'--example','caustic_camera_demo','--',str(out/'camera')])
    sibling=(root.parent/'dashiCORE/native_fourier/Cargo.toml').is_file()
    if sibling:
        room_build=run('room_build',base+['test',*release,room,'--no-run','--all-targets'])
        room_tests=room_build and run('room_tests',base+['test',*release,room,'--lib','--tests'])
        room_run=room_build and run('room',base+['run',*release,room,'--example','oriented_visual_demo','--',str(out/'room'),'48','32','1','31'])
    else:
        report['stages']['room_build']={'status':'blocked','reason':'local sibling dashiCORE/native_fourier missing'}
        room_build=room_tests=room_run=False;save()
    report['gates']['D0']='pass' if tests and room_tests else ('blocked' if not sibling else 'fail')
    for name,ok,validator in [('camera',camera,camera_gates),('room',room_run,room_gates)]:
        if not ok: continue
        try:
            log=(out/(name+'.log')).read_text(errors='replace')
            if name=='camera':
                result=validator(log);camera_images(out/'camera',result)
            else: result=validator(log,out/'room')
            report[name]=result
        except (ValueError,KeyError,OSError) as e:report[name]={'validation_error':str(e)}
        save()
    for key in ('D1','D2','D3'):
        report['gates'][key]='pass' if all(report.get(n,{}).get(key) is True for n in ('camera','room')) else ('fail' if camera and room_run else 'incomplete')
    report['performance_claim']='none; compare matched coverage and actual stage counters/timings; resource log is whole process, not allocator inventory'
    save();print(json.dumps(report['gates']));return 0 if all(x=='pass' for x in report['gates'].values()) else 1


class Tests(unittest.TestCase):
    def fixture(self):
        lines=[]
        for p in PHASES:
            lines += [f'gate camera {p} positive=400 positive_admitted=360 uncertain=0 uncertain_admitted=0 dark=276 dark_admitted=276',
                      f'gate scalar {p} demands=676 pixels=676',f'gate replay {p} exact=1']
        return '\n'.join(lines+['gate scalar precision_restore demands=676 pixels=676','gate replay precision_restore exact=1','gate static camera queries=0 copies=0 samples=0 facets=0'])
    def test_camera(self):
        log=self.fixture();self.assertTrue(all(camera_gates(log)[k] for k in ('D1','D2','D3')))
        self.assertFalse(camera_gates(log.replace('positive_admitted=360','positive_admitted=359'))['D2'])
        self.assertFalse(camera_gates(log.replace('positive=400 positive_admitted=360','positive=0 positive_admitted=0').replace('dark=276 dark_admitted=276','dark=676 dark_admitted=676'))['D1'])
        self.assertFalse(camera_gates(log.replace('samples=0','samples=1'))['D3'])
        self.assertFalse(camera_gates(log.replace('gate scalar moving','missing scalar moving'))['D3'])
        with self.assertRaises(ValueError):camera_gates(log+'\ngate camera focused positive=1')
    def test_ppm(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'x.ppm';p.write_bytes(b'P6\n1 1\n255\n\x00\x01\x02');self.assertEqual(ppm(p),(1,1,b'\x00\x01\x02'))
            p.write_bytes(b'P6\n1 1\n255\n\x00');self.assertRaises(ValueError,ppm,p)
    def test_room(self):
        with tempfile.TemporaryDirectory() as d:
            out=Path(d)
            for name in ('00_coarse','01_refined','02_moved','03_moved_cold','01_refined_tiles','01_static_replay_tiles'):
                (out/(name+'_status.ppm')).write_bytes(b'P6\n1 1\n255\n'+b'\xff'*3)
                (out/(name+'_admitted.ppm')).write_bytes(b'P6\n1 1\n255\n'+b'\x12\x34\x56')
            log='gate room replay warm=1 cold=1 common=1 coverage_mismatch=0 tile_warm=1 tile_cold=1 tile_common=1 tile_coverage_mismatch=0\ngate room static exact=1 admitted=1'
            self.assertTrue(all(room_gates(log,out)[k] for k in ('D1','D2','D3')))
            self.assertFalse(room_gates(log.replace('common=1','common=0'),out)['D3'])
            self.assertFalse(room_gates(log.replace('coverage_mismatch=0','coverage_mismatch=1'),out)['D3'])
            (out/'03_moved_cold_admitted.ppm').write_bytes(b'P6\n1 1\n255\n'+b'\x12\x34\x57')
            self.assertFalse(room_gates(log,out)['D3'])
    def test_stage(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d);self.assertEqual(stage('ok',[sys.executable,'-c','print(42)'],p,p,5)['status'],'pass')
            self.assertEqual(stage('bad',[sys.executable,'-c','raise SystemExit(3)'],p,p,5)['status'],'fail')
            self.assertEqual(stage('slow',[sys.executable,'-c','import time; time.sleep(3)'],p,p,1)['status'],'timeout')


if __name__=='__main__':
    if sys.argv[1:]==['--self-test']:unittest.main(argv=[sys.argv[0]])
    else:raise SystemExit(main())
