#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <zlib.h>
int main(){ z_stream s; memset(&s,0,sizeof s); inflateInit2(&s,47); size_t I=1<<20,O=1<<22; unsigned char*in=malloc(I),*out=malloc(O); int r=Z_OK;
 for(;;){ if(s.avail_in==0){ s.avail_in=fread(in,1,I,stdin); s.next_in=in; if(s.avail_in==0) break; } s.next_out=out; s.avail_out=O; r=inflate(&s,Z_NO_FLUSH); size_t n=O-s.avail_out; if(n&&fwrite(out,1,n,stdout)!=n) return 1; if(r==Z_STREAM_END){ inflateReset(&s);} else if(r!=Z_OK&&r!=Z_BUF_ERROR){ fprintf(stderr,"zerr %d %s\n",r,s.msg?s.msg:""); return 2; } }
 return 0; }
