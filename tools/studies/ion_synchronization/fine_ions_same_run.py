"""the fine ions shown above the redrawn coarse ones must come from the same run. same_run.py data.json: adds ph.finenew, and the run where all the hidden ions are redrawn (PH_drawall: band=0): ph.newall, ph.fineall; and the run with fine cells everywhere (PH_truth): ph.truth"""
import numpy as np,base64,json,sys,particles as ph
rng=np.random.default_rng(3); d=json.load(open(sys.argv[1]))
def pts(run,t,l,n):
    x,v,w,_=ph.ions(run,t,l); m=(x>-30)&(x<13)&(abs(v[:,0])<9); x,v,w=x[m],v[m,0],w[m]; k=rng.choice(len(x),n,p=w/w.sum()); return base64.b64encode(np.stack([np.round((x[k]+30)/43*255),np.round((v[k]+9)/18*255)],1).astype('u1').tobytes()).decode()
d['ph']['finenew']=[pts('PH_draw',t,1,1700) for t in d['ph']['t']]; d['ph']['newall']=[pts('PH_drawall',t,0,2800) for t in d['ph']['t']]; d['ph']['fineall']=[pts('PH_drawall',t,1,1700) for t in d['ph']['t']]; d['ph']['truth']=[pts('PH_truth',t,0,2800) for t in d['ph']['t']]; json.dump(d,open(sys.argv[1],'w'),separators=(',',':'))
