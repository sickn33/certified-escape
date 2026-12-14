"""Re-enclose the terminal supremum for all accepted networks. For use after cert.py."""
from cert import *
def sharp(tag):
    margin,b,hi,lo=invoke(['./sharp',tag+'.net']).split()
    assert int(b)==16640 and float(margin)>0 and 0<float(lo)<=float(hi)
    def floor_speed(e,scale):
        return math.isqrt(int(Q(float(e))*MU/RSOI*scale**2*10**6))
    lower=floor_speed(lo,10**9)
    upper=floor_speed(hi,10**9)+1
    assert 0<upper-lower<=2
    return (lower,upper,floor_speed(hi,1000)+1)
def replay():
    verified={row['sha256']:row for row in csv.DictReader(open('replay.csv'))}
    data={}
    for row in csv.DictReader(open('curve.csv')):
        if not row['upper_mm_s']:continue
        tag=row['checkpoint'];h=row['sha256']
        assert verified[h]['upper_mm_s']==row['upper_mm_s'] and hashlib.sha256(Path(tag+'.net').read_bytes()).hexdigest()==h
        if h not in data:data[h]=sharp(tag)
        print(tag,*data[h],flush=True)
        assert list(data[h])==[int(row[k]) for k in ('trace_lower_nm_s','trace_upper_nm_s','sharp_mm_s')]
if __name__=='__main__':replay()
