// write.cpp as it stands. When it finishes, the final world is printed: one line per cell, its sites, then 1 for each wall it writes (opposite the site in the same place), then its time.
#include "write.cpp"
struct Print{~Print(){printf("world\n");for(auto&c:C){for(int i=0;i<=D;i++)printf("%d ",c.v[i]);for(int i=0;i<=D;i++)printf("%d ",int(c.w>>i&1));printf("%.17g\n",c.t);}}} print_at_exit;
