// cells.cpp as it stands. When it finishes, the final network is printed: one line per cell, site:moment for each of its sites. Nothing else is passed on.
#include "cells.cpp"
struct Print{~Print(){printf("network\n");for(auto&c:C){for(int i=0;i<=D;i++)printf("%d:%d ",c.v[i],layer[c.v[i]]);printf("\n");}}} print_at_exit;
