import numpy as np, sys
def load(run):
    d=np.loadtxt(run+'/constraint_norms.dat',comments='#')
    return d
if __name__=='__main__':
    for run in sys.argv[1:]:
        d=load(run); every=max(1,len(d)//15)
        print(run)
        print('     t      Ham       Gauss    zAH     R_AH     Q_AH    M_AH(RN)  Q_AH/M_AH  Q(z3)    M(z3)   Q(z2)    M(z2)  alpha_c')
        for r in list(d[::every])+[d[-1]]:
            R=r[24];Qa=r[23];Ma=(R*R+Qa*Qa)/(2*R) if R>0 else 0
            print('%7.1f %9.2e %9.2e %6.3f %8.4f %8.4f %8.4f %8.5f %9.5f %8.4f %8.4f %8.4f %.4f'%(r[0],r[1],r[19],r[5],R,Qa,Ma,Qa/Ma if Ma else 0,r[32],r[33],r[29],r[30],r[10]))
