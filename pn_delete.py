import numpy as np

def pn_delete(symbol: np.asarray):
    ans=np.empty(dtype=symbol.dtype,shape=symbol.shape)
    a=np.empty(shape=32767,dtype=np.uint8)
    a[0:15]=[0,0,0,0,0,0,1,0,0,0,0,0,0,1,0]
    for i in range(15, len(a)):
        a[i]=a[i-15]^a[i-14]
    for s in np.arange(300)+2:
        for k in np.arange(1020):
            d=1020*(s-17)+k
            h=a[(d+16327)%32767]
            l=1^a[(d+16320)%32767]
            rho=(2*h+l+1)%4
            ans[s-2][k]=symbol[s-2][k]*np.exp(-1j*np.pi*rho/2)
    return ans