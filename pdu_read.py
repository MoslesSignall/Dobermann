import numpy as np

def pdu_read(header_bytes:bytes):
    byte_array = np.frombuffer(header_bytes, dtype=np.uint8)
    header_bits = np.unpackbits(byte_array, bitorder='big')

    if header_bits[5]==0:
        print("这是PDU-1：",header_bytes.hex(" ").upper())
    if header_bits[5]==1:
        print("这是PDU-2：",header_bytes.hex(" ").upper())
    msc=header_bits[12]+2*header_bits[13]+4*header_bits[14]+8*header_bits[15]
    ans=np.zeros((msc,2),dtype=np.uint16)
    for i in range(msc):
        for j in range(8):
            ans[i][0]=ans[i][0]+header_bits[16+20*i+j]*(2**j)
        for j in range(12):
            ans[i][1]=ans[i][1]+header_bits[24+20*i+j]*(2**j)
    print("本帧中MSC的种类:",msc)
    print(ans)
    return ans