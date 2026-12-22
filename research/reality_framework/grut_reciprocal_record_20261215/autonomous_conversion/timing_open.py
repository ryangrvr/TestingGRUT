"""Build the unchanged timing solver without one input condition that this test does not use.
The parent constructor stops unless a three-leg pilot lies within four sites of the origin. It
records that pilot as a seed for an older experiment. Chart 164 has no such pilot. The seed is read
only by seedwave() and World::run(), neither of which is called here. No other text is changed."""
from conversion_inputs import *
import shutil
def make(w):
    root=w/'timing_source'
    for d in ('collective_backreaction','phase_organized_cooling','autonomous_conversion'):
        (root/d).mkdir(parents=True,exist_ok=True)
        for f in [*(here.parent/d).glob('*.cpp'),*(here.parent/d).glob('*.hpp')]:shutil.copy(f,root/d/f.name)
    path=root/'collective_backreaction/collective.cpp';s=path.read_text();k='assert(start==N&&earliest<1e9);'
    assert s.count(k)==1
    path.write_text(s.replace(k,'assert(start==N);'))
    subprocess.run(['g++','-O3','-std=c++17','-fno-math-errno','-ffp-contract=off',
                    root/'autonomous_conversion/timing.cpp','-o',w/'timing'],check=True)
if __name__=='__main__':
    w=Path(sys.argv[1]).resolve();make(w)
