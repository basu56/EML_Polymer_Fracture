import re, sys, numpy as np
def read(fn):
    t=open(fn).read()
    def arr(name, cast=float):
        m=re.search(r'<DataArray[^>]*Name="%s"[^>]*>(.*?)</DataArray>'%name, t, re.S)
        return np.array(m.group(1).split(), dtype=cast)
    m=re.search(r'<Points>\s*<DataArray[^>]*>(.*?)</DataArray>', t, re.S)
    P=np.array(m.group(1).split(),float).reshape(-1,3)[:,:2]
    conn=arr("connectivity",int).reshape(-1,3)
    out=dict(P=P,T=conn,p=arr("eq_plastic_strain"),vm=arr("von_Mises_stress"))
    return out
d0=read(sys.argv[1]); d1=read(sys.argv[2])
np.savez_compressed(sys.argv[3], P=d0["P"], T=d0["T"], p_init=d0["p"], p_ss=d1["p"])
print(d0["P"].shape, d0["T"].shape, d0["p"].max(), d1["p"].max())
