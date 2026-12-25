import sys,re,urllib.request,urllib.parse
def ls(prefix,delim='/',maxk=1000,pages=1,start=None):
    tok=None; P=[];K=[]
    for i in range(pages):
        q={'list-type':'2','prefix':prefix,'max-keys':str(maxk)}
        if delim: q['delimiter']=delim
        if tok: q['continuation-token']=tok
        elif start: q['start-after']=start
        s=urllib.request.urlopen('https://stpubdata.s3.amazonaws.com/?'+urllib.parse.urlencode(q),timeout=60).read().decode()
        P+=re.findall(r'<CommonPrefixes><Prefix>(.*?)</Prefix>',s)
        K+=[(a,b[:10],int(c)) for a,b,c in re.findall(r'<Key>(.*?)</Key><LastModified>(.*?)</LastModified>.*?<Size>(.*?)</Size>',s)]
        m=re.search(r'<NextContinuationToken>(.*?)</NextContinuationToken>',s)
        if not m: break
        tok=m.group(1)
    return P,K
if __name__=='__main__':
    for p in sys.argv[1:]:
        P,K=ls(p); print('==',p,len(P),len(K)); print('  dirs',P[:8],'...',P[-6:]); print('  keys',K[:6])
