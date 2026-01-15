from scipy import optimize

class Make_Up_Flow_Balaner(object):
    def __init__(self) -> None:
        pass

    def solve(self,target_CaO_conversion):   
        # target_CaO_conversion should be less than 0.66, otherwise no result
        X=target_CaO_conversion
        r=optimize.brentq(self._f,-0.1,1,args=(X,),rtol=1e-4)

        results={}
        results["make_up_ratio"]=r
        # results["calcination_fraction"]=X/(r+(1-r)*X) #fcalc
        results["calcination_fraction"]=1  #fcalc 煅烧转化率 1
        # results["caco3_mole_fraction_calciner_outlet"]=r*(1-X) #Y
        results["caco3_mole_fraction_calciner_outlet"]=0 #Y 煅烧器出口caco3  0
        return results


    def _f(self,make_up_ratio,target_CaO_conversion):
        # correlation between average CaO conversion and make_up ratio
        # 根据 https://doi.org/10.1016/j.solmat.2023.112593 拟合出的数据
        a1=1.36263
        a2=0.37109
        f1=0.32154
        f2=0.88084
        b=0.40223
        b=0.50903
        r=make_up_ratio
        X=0.1
        X_1=0
        eps=1e-4
        while abs(X-X_1)>eps:
            X_1=X
            # fcalc=X/(r+(1-r)*X)
            fcalc=1
            r0=r*(1-fcalc)/(r+(1-r)*fcalc)
            X=(r+r0)*fcalc*(a1*f1*f1/(r+fcalc*(1-f1))+a2*f2*f2/(r+fcalc*(1-f2))+b/r)
            #X=(r+r0)*fcalc*(a1*f1*f1/(r+fcalc*(1-f1))+a2*f2*f2/(r+fcalc*(1-f2))+b/r)
        return target_CaO_conversion-X
    
    def _f1(self,make_up_ratio,target_CaO_conversion):
        # correlation between average CaO conversion and make_up ratio
        # 根据 http://dx.doi.org/10.1016/j.jtice.2014.09.020 拟合出的数据
        a1=0.3183
        a2=0.14626
        f1=0.15112
        f2=0.96786
        b=0.50903
        r=make_up_ratio
        X=0.1
        X_1=0
        eps=1e-4
        while abs(X-X_1)>eps:
            X_1=X
            # fcalc=X/(r+(1-r)*X)
            fcalc=1
            r0=r*(1-fcalc)/(r+(1-r)*fcalc)
            X=(r+r0)*fcalc*(a1*f1*f1/(r+fcalc*(1-f1))+a2*f2*f2/(r+fcalc*(1-f2))+b/r)
            #X=(r+r0)*fcalc*(a1*f1*f1/(r+fcalc*(1-f1))+a2*f2*f2/(r+fcalc*(1-f2))+b/r)
        return target_CaO_conversion-X


if __name__ == '__main__':
    target_CaO_conversion = 0.5
    print(f'target_CaO_conversion = {target_CaO_conversion}')
    mufb = Make_Up_Flow_Balaner()
    results = mufb.solve(target_CaO_conversion)
    make_up_ratio = results["make_up_ratio"]

    print(f'make_up_ratio = {make_up_ratio}')


