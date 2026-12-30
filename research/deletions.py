from photofit import run,ProcessPoolExecutor
if __name__=='__main__':
 jobs=[('omit'+str(i),'photo_main',dict(hold=i))for i in [13,27,67,101,102]]
 with ProcessPoolExecutor(4)as p:res=list(p.map(run,jobs))
