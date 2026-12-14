import numpy as np

def get_length(msc):
    base=np.zeros(256)
    base[5]=1
    base[9]=1
    base[10]=2
    base[21]=2
    base[27]=3
    base[28]=3
    base[37]=3
    base[68]=4
    ans=np.zeros(5,dtype=np.uint64)
    for i in range(msc.shape[0]):
        ans[i]=2048*base[msc[i][0]]*msc[i][1]
    ans[4]=np.sum(ans[0:4])
    ans.dtype=np.uint64
    return ans # ans[4]存储总长度，ans[0:4]存储每种MSC的长度

def msc_read(symbol,msc,pdu_l):
    msc_l=get_length(msc)
    symbol=symbol.reshape(1,symbol.size)
    symbol_cut=symbol[0,int(pdu_l):int(pdu_l+msc_l[4])]

    ans=np.zeros((1,msc_l[4]),dtype=np.uint8)
    count=0
    for i in range(msc.shape[0]):
        msc_l_add=0
        for j in range(i):
            msc_l_add=msc_l_add+msc_l[j]
        if msc[i][0]==5: # 现在只有code5的情况
            for j in range(msc_l[i]):
                ans[0,count]=1 if symbol_cut[int(msc_l_add+j)].real<0 else 0
                count=count+1

        # 假设这里还有code 10等其他的编码

    return ans # ans是一个若干长度的矩阵，对应的是传入的MSC所指示的内容的01比特（没有经过后续的信源解码/信道解码）