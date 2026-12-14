"""Oriented tanh features for a new zero-readout start."""
import numpy as np
W=np.array([[0,0,0,.72],[0,0,0,1.46],[.6,0,0,.72],[.6,0,0,-.72],[0,.43,0,.73],[.3,.46,0,.33],[.4,0,.2,.91],[.41,-.49,-.25,-.6]])
a=np.r_[W.flatten(),[.44,.36,.45,.45,.37,-.31,-.27,.55],np.ones(8),np.zeros(21)]
assert a.size==69
np.savetxt('s10.net',a[None],fmt='%.17g')
