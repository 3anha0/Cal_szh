import os
import sys
CaLRepo = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
# print(CaLRepo)
sys.path.append(f"{CaLRepo}/utilities/")

import math
import numpy as np
import CoolProp.CoolProp as CP
from pyBoilerStandard import Boiler_Standard
from scipy import optimize


class Boiler(object):
    def __init__(self, parameters)-> None:

        flue_gas_parameters = self.flue_gas_parameters(parameters["flue_gas_composition"])
        self._flue_gas_composition = flue_gas_parameters["flue_gas_composition"]
        self._flue_gas_name = flue_gas_parameters["flue_gas_name"]

        self._p_flue_gas = parameters["p_flue_gas"]
        self._T_combustion = parameters["T_combustion"]
        self._coal_air_ratio = parameters["coal_air_ratio"]
        self._ash_fraction = parameters["ash_fraction"]

        self._p_amb = parameters["p_amb"]
        self._T_amb = parameters["T_amb"]
        
        self._T_water_superheat = parameters["T_water_superheat"]
        self._T_water_supply = parameters["T_water_supply"]
        self._p_water_supply = parameters["p_water_supply"]
        self._m_water_supply = parameters["m_water_supply"]

        self._T_water_reheat_in = parameters["T_water_reheat_in"]
        self._p_water_reheat_in = parameters["p_water_reheat_in"]
        self._m_water_reheat_total = parameters["m_water_reheat_total"]
        #self._reheat_proportion = parameters["reheat_proportion"]  #锅炉再热比例
        #self._m_water_reheat_boiler = self._m_water_reheat_total*self._reheat_proportion_boiler
        #self._m_water_reheat_carb = self._m_water_reheat_total - self._m_water_reheat_boiler
        self._T_water_critical = CP.PropsSI('T', 'P', self._p_water_supply, 'Q', 1, "REFPROP::water")-273.15+0.001
       
        #换热系数
        self._HTC_EHS = parameters["HTC_EHS"] #蒸发受热面
        self._HTC_SH_H = parameters["HTC_SH_H"] #高过
        self._HTC_RH = parameters["HTC_RH"] #再热器
        self._HTC_SH_L = parameters["HTC_SH_L"] #低过
        self._HTC_ECO = parameters["HTC_ECO"] #省煤器
        self._HTC_AH = parameters["HTC_AH"] #空预

        self._boiler_standard_results = self._boiler_standard()
        #print(self._boiler_standard_results["HXA_ehs"])
        self._HXA_ehs = self._boiler_standard_results["HXA_ehs"]
        self._HXA_sh_l = self._boiler_standard_results["HXA_sh_l"]
        self._HXA_rh = self._boiler_standard_results["HXA_rh"]
        #self._HXA_rh = 369.05
        self._HXA_eco = self._boiler_standard_results["HXA_eco"]
        self._HXA_ah = self._boiler_standard_results["HXA_ah"]
        self._HXA_sh_h = self._boiler_standard_results["HXA_sh_h"]
        
        self._p_stream_exhaust = parameters["p_stream_exhaust"]  #汽轮机组低压缸出口乏汽 

    def solve(self,  inputs):

        #给定两个变量初始猜测值，猜测值若与真实值相差稍大则无法收敛，因此猜测值应为由三个输入的决策变量得出的近似值，由真实值拟合得到
        if inputs["HXA_rh"]<380:
            T_fg2_0 = 839.0725149 + 601.4135797*inputs["reheat_proportion"] - \
                      0.095670879*inputs["HXA_sh_h"]-0.997983197*inputs["HXA_rh"]
        else :
            T_fg2_0 = 761.5150345 + 423.629569*inputs["reheat_proportion"] - \
                      0.077111722*inputs["HXA_sh_h"]-0.494580653*inputs["HXA_rh"]
        T_w3_0 = 375
        #print(f'T_fg2_0={T_fg2_0}')

        T_fg2_and_T_w3 = optimize.fsolve(self._f, [T_fg2_0, T_w3_0] , args = ( inputs, ))
        T_fg2, T_w3 = T_fg2_and_T_w3
        #print(f'T_fg2={T_fg2}, T_w3={T_w3}')

        Q_rh, m_fg, T_fg3 = self.reheater(T_fg2, inputs["reheat_proportion"], inputs["HXA_rh"])  #目前已知：烟气2 3 ; 水3 ; m_fg
        Q_sh_h, T_fg1, T_w4 = self.superheater_high(T_fg2,T_w3, m_fg, inputs["HXA_sh_h"])    #目前已知：烟气1 2 3 ; 水3 4 ; m_fg 
        Q_sh_l, T_fg4, T_w2, h_w2, q_w2 = self.superheater_low(T_fg3, T_w3, m_fg)        #目前已知：烟气1 2 3 4 ; 水2 3 4 ; m_fg
        Q_eco, T_fg5, T_w1 = self.economizer(T_fg4, self._T_water_supply, m_fg)      #目前已知：烟气1 2 3 4 5 ; 水1 2 3 4 ; m_fg

        h_fg0 = CP.PropsSI('H', 'T', self._T_combustion+273.15, 'P', self._p_flue_gas, self._flue_gas_name)
        h_fg1 = CP.PropsSI('H', 'T', T_fg1+273.15, 'P', self._p_flue_gas, self._flue_gas_name)
        Q_ehs = m_fg*(h_fg0-h_fg1)
        
        m_coal = m_fg/(1 + self._coal_air_ratio - self._ash_fraction)
        m_air = m_coal*self._coal_air_ratio
        Q_ah, T_fg6, T_air_out = self.airheat(T_fg5, self._T_amb, m_fg, m_air)  #最后求解空预

        results = {}
        results["reheat_proportion"] = inputs["reheat_proportion"]
        results["m_coal"] = m_coal
        results["m_coal_decrease_rate"] = (self._boiler_standard_results["m_coal"] - m_coal)/       \
                                            self._boiler_standard_results["m_coal"]   #煤耗下降比例

        results["HXA_ehs"] = self._HXA_ehs
        results["HXA_sh_h"] = inputs["HXA_sh_h"]
        results["HXA_shh_increase_rate"] = (inputs["HXA_sh_h"]-self._HXA_sh_h)/self._HXA_sh_h  #高过面积增加比例
        results["HXA_rh"] = inputs["HXA_rh"]
        results["HXA_rh_decrease_rate"] = (self._HXA_rh-results["HXA_rh"])/self._HXA_rh     
        results["HXA_sh_l"] = self._HXA_sh_l
        results["HXA_eco"] = self._HXA_eco
        results["HXA_ah"] = self._HXA_ah

        #水侧
        results["T_w0"] = self._T_water_supply
        results["T_w1"] = T_w1
        results["T_w2"] = T_w2
        results["T_w3"] = T_w3
        results["T_w4"] = T_w4
        results["q_w2"] = q_w2   #水冷壁出口蒸汽干度
        results["T_water_critical"] = self._T_water_critical-0.001
        results["T_reheat_water_in"] = self._T_water_reheat_in
        results["T_reheat_water_out"] = self._T_water_superheat
        results["m_water_supply"] = self._m_water_supply
        results["p_water_supply"] = self._p_water_supply
        results["m_water_reheat_total"] = self._m_water_reheat_total 
        results["m_water_reheat_boiler"] = results["m_water_reheat_total"]*results["reheat_proportion"]
        results["p_water_reheat"] = self._p_water_reheat_in
        
        #烟气侧
        results["flue_gas_composition"] = self._flue_gas_composition
        results["T_fg0"] = self._T_combustion
        results["T_fg1"] = T_fg1
        results["T_fg2"] = T_fg2
        results["T_fg3"] = T_fg3
        results["T_fg4"] = T_fg4
        results["T_fg5"] = T_fg5
        results["T_fg6"] = T_fg6
        results["m_flue_gas"] = m_fg
        results["p_flue_gas"] = self._p_flue_gas

        #空气
        results["T_air_cold"] = self._T_amb
        results["T_air_out"] = T_air_out
        results["m_air"] = m_air
        results["p_air"] = self._p_amb

        results["ash_ratio"] = self._ash_fraction
        results["m_ash"] = m_coal*results["ash_ratio"]
        results["T_amb"] = self._T_amb

        #各换热器负荷
        results["Q_ehs"] = Q_ehs
        results["Q_sh_h"] = Q_sh_h
        results["Q_rh"] = Q_rh
        results["Q_sh_l"] = Q_sh_l
        results["Q_eco"] = Q_eco
        results["Q_ah"] = Q_ah

        results["energy_eff"] = self.energy_analysis()
        results["boiler_standard_results"] = self._boiler_standard_results

        return results


    def _f(self, initial_value , inputs):
        T_fg2 = float(initial_value[0])
        T_w3  = float(initial_value[1])
        Q_rh, m_fg, T_fg3 = self.reheater(T_fg2, inputs["reheat_proportion"], inputs["HXA_rh"])             #目前已知：烟气2 3 ; 水3 ; m_fg
        Q_sh_h, T_fg1, T_w4 = self.superheater_high(T_fg2,T_w3, m_fg, inputs["HXA_sh_h"]) #目前已知：烟气1 2 3 ; 水3 4 ; m_fg 
        Q_sh_l, T_fg4, T_w2, h_w2, q_w2 = self.superheater_low(T_fg3, T_w3, m_fg)               #目前已知：烟气1 2 3 4 ; 水2 3 4 ; m_fg
        Q_eco, T_fg5, T_w1 = self.economizer(T_fg4, self._T_water_supply, m_fg)           #目前已知：烟气1 2 3 4 5 ; 水1 2 3 4 ; m_fg

        #至此所有变量都已经求出，以下：带入并验证EHS
        k = self._HTC_EHS
        HXA = self._HXA_ehs
        T_fg0 = self._T_combustion
        p_water = self._p_water_supply
        m_water = self._m_water_supply
        flue_gas_name = self._flue_gas_name
        p_fg = self._p_flue_gas
        h_w1 = CP.PropsSI('H', 'T', T_w1+273.15, 'P', p_water, "REFPROP::water")
        #h_w2 = CP.PropsSI('H', 'T', T_w2+273.15, 'P', p_water, "REFPROP::water")
        h_fg0 = CP.PropsSI('H', 'T', T_fg0+273.15, 'P', p_fg, flue_gas_name)
        h_fg1 = CP.PropsSI('H', 'T', T_fg1+273.15, 'P', p_fg, flue_gas_name)

        deltaT1 = T_fg0-T_w2
        deltaT2 = T_fg1-T_w1
        lmtd = (deltaT1-deltaT2)/(math.log(deltaT1)-math.log(deltaT2))
        a = (k*HXA*lmtd - m_water*(h_w2-h_w1))/1000
        b = (m_fg*(h_fg0-h_fg1) - m_water*(h_w2-h_w1))/1000
        #print(f'a = {a}, b = {b}')
        return  [a,b]


    #求解再热器
    def reheater(self, T_fg_in, r, HXA):
        T_water_in = self._T_water_reheat_in
        T_water_out = self._T_water_superheat
        p_water = self._p_water_reheat_in
        p_fg = self._p_flue_gas
        h_water_in = CP.PropsSI('H', 'T', T_water_in+273.15, 'P', p_water, "REFPROP::water")
        h_water_out = CP.PropsSI('H', 'T', T_water_out+273.15, 'P', p_water, "REFPROP::water")
        m_water = r*self._m_water_reheat_total
        Q = m_water*(h_water_out-h_water_in) #再热器负荷
        flue_gas_name = self._flue_gas_name
        k = self._HTC_RH

        myroot = optimize.fsolve(self._f_reheater, T_fg_in-100, 
                                    args=(k,HXA,Q,T_fg_in,T_water_in,T_water_out,)) #求非线性方程的解T_fg_out(T_fg3)
        T_fg_out = myroot[0]

        h_fg_in = CP.PropsSI('H', 'T', T_fg_in+273.15, 'P', p_fg, flue_gas_name)
        h_fg_out = CP.PropsSI('H', 'T', T_fg_out+273.15, 'P', p_fg, flue_gas_name)
        m_fg = Q/(h_fg_in-h_fg_out)
    
        return Q, m_fg, T_fg_out

    def _f_reheater(self, T_fg_o, k,HXA,Q,T_fg_in,T_water_in,T_water_out):
        T_fg_out = T_fg_o[0]
        return (Q - \
            k*HXA*((T_fg_in-T_water_out)-(T_fg_out-T_water_in))/(math.log(T_fg_in-T_water_out)-math.log(T_fg_out - T_water_in)))/1000
    
    #求解高过
    def superheater_high(self,  T_fg_out,T_water_in, m_fg, HXA):
        m_water = self._m_water_supply
        p_water = self._p_water_supply
        p_fg = self._p_flue_gas
        k = self._HTC_EHS
        flue_gas_name = self._flue_gas_name

        myroot = optimize.fsolve(self._f_sh_h , T_fg_out+100,
                                args=(m_water,p_water,T_water_in,m_fg,p_fg,T_fg_out,k,HXA,flue_gas_name)) #求T_fg_in(T_fg1)
        T_fg_in = myroot[0]
        h_fg_in = CP.PropsSI('H', 'T', T_fg_in+273.15, 'P', p_fg, flue_gas_name)
        h_fg_out = CP.PropsSI('H', 'T', T_fg_out+273.15, 'P', p_fg, flue_gas_name)
        Q = m_fg*(h_fg_in-h_fg_out)
        h_water_in = CP.PropsSI('H', 'T', T_water_in+273.15, 'P', p_water, "REFPROP::water")
        h_water_out = Q/m_water + h_water_in
        T_water_out = CP.PropsSI('T', 'H', h_water_out, 'P', p_water, "REFPROP::water") - 273.15 # T_water4

        return Q, T_fg_in, T_water_out
    
    def _f_sh_h(self, T_fg_i,  m_water,p_water,T_water_in,m_fg,p_fg,T_fg_out,k,HXA,flue_gas_name):
        T_fg_in = T_fg_i[0]
        h_fg_in = CP.PropsSI('H', 'T', T_fg_in+273.15, 'P', p_fg, flue_gas_name)
        h_fg_out = CP.PropsSI('H', 'T', T_fg_out+273.15, 'P', p_fg, flue_gas_name)
        h_water_in = CP.PropsSI('H', 'T', T_water_in+273.15, 'P', p_water, "REFPROP::water")
        h_water_out = m_fg/m_water*(h_fg_in-h_fg_out)+h_water_in
        T_water_out = CP.PropsSI('T', 'H', h_water_out, 'P', p_water, "REFPROP::water") - 273.15

        return (k*HXA*(T_fg_in-T_water_out-T_fg_out+T_water_in)/(math.log(T_fg_in-T_water_out)-math.log(T_fg_out-T_water_in)) - \
               m_fg*(h_fg_in-h_fg_out))/1000
    
    #求解低过
    def superheater_low(self, T_fg_in, T_water_out, m_fg ):
        m_water = self._m_water_supply
        p_water = self._p_water_supply
        p_fg = self._p_flue_gas
        k = self._HTC_SH_L
        HXA = self._HXA_sh_l
        flue_gas_name = self._flue_gas_name

        myroot = optimize.fsolve(self._f_sh_l , T_fg_in-100,
                                args=(m_water,p_water,T_water_out,m_fg,p_fg,T_fg_in,k,HXA,flue_gas_name)) #求T_fg_out(T_fg4)
        T_fg_out = myroot[0]
        h_fg_in = CP.PropsSI('H', 'T', T_fg_in+273.15, 'P', p_fg, flue_gas_name)
        h_fg_out = CP.PropsSI('H', 'T', T_fg_out+273.15, 'P', p_fg, flue_gas_name)
        Q = m_fg*(h_fg_in-h_fg_out)
        h_water_out = CP.PropsSI('H', 'T', T_water_out+273.15, 'P', p_water, "REFPROP::water")
        h_water_in = h_water_out-Q/m_water
        T_water_in = CP.PropsSI('T', 'H', h_water_in, 'P', p_water, "REFPROP::water") - 273.15  #T_water2
        q_water_in = CP.PropsSI('Q', 'H', h_water_in, 'P', p_water, "REFPROP::water")   #水冷壁出口H2O干度

        return Q, T_fg_out, T_water_in, h_water_in, q_water_in

    def _f_sh_l(self, T_fg_o,  m_water,p_water,T_water_out,m_fg,p_fg,T_fg_in,k,HXA,flue_gas_name):
        T_fg_out = T_fg_o[0]
        h_fg_in = CP.PropsSI('H', 'T', T_fg_in+273.15, 'P', p_fg, flue_gas_name)
        h_fg_out = CP.PropsSI('H', 'T', T_fg_out+273.15, 'P', p_fg, flue_gas_name)
        h_water_out = CP.PropsSI('H', 'T', T_water_out+273.15, 'P', p_water, "REFPROP::water")
        h_water_in = h_water_out - m_fg/m_water*(h_fg_in-h_fg_out)
        T_water_in = CP.PropsSI('T', 'H', h_water_in, 'P', p_water, "REFPROP::water") - 273.15

        return (k*HXA*(T_fg_in-T_water_out-T_fg_out+T_water_in)/(math.log(T_fg_in-T_water_out)-math.log(T_fg_out-T_water_in)) - \
               m_fg*(h_fg_in-h_fg_out))/1000

    #求解省煤器
    def economizer(self, T_fg_in, T_water_in, m_fg):
        m_water = self._m_water_supply
        p_water = self._p_water_supply
        p_fg = self._p_flue_gas
        k = self._HTC_ECO
        HXA = self._HXA_eco
        flue_gas_name = self._flue_gas_name

        myroot = optimize.fsolve(self._f_eco , T_fg_in-100,
                                args=(m_water,p_water,T_water_in,m_fg,p_fg,T_fg_in,k,HXA,flue_gas_name)) #求T_fg_out(T_fg5)
        T_fg_out = myroot[0]
        h_fg_in = CP.PropsSI('H', 'T', T_fg_in+273.15, 'P', p_fg, flue_gas_name)
        h_fg_out = CP.PropsSI('H', 'T', T_fg_out+273.15, 'P', p_fg, flue_gas_name)
        Q = m_fg*(h_fg_in-h_fg_out)
        h_water_in = CP.PropsSI('H', 'T', T_water_in+273.15, 'P', p_water, "REFPROP::water")
        h_water_out = Q/m_water + h_water_in
        T_water_out = CP.PropsSI('T', 'H', h_water_out, 'P', p_water, "REFPROP::water") - 273.15 # T_water1

        return Q, T_fg_out, T_water_out

    def _f_eco(self, T_fg_o,    m_water,p_water,T_water_in,m_fg,p_fg,T_fg_in,k,HXA,flue_gas_name):
        T_fg_out = T_fg_o[0]
        h_fg_in = CP.PropsSI('H', 'T', T_fg_in+273.15, 'P', p_fg, flue_gas_name)
        h_fg_out = CP.PropsSI('H', 'T', T_fg_out+273.15, 'P', p_fg, flue_gas_name)
        h_water_in = CP.PropsSI('H', 'T', T_water_in+273.15, 'P', p_water, "REFPROP::water")
        h_water_out = m_fg/m_water*(h_fg_in-h_fg_out)+h_water_in
        T_water_out = CP.PropsSI('T', 'H', h_water_out, 'P', p_water, "REFPROP::water") - 273.15
        
        return (k*HXA*(T_fg_in-T_water_out-T_fg_out+T_water_in)/(math.log(T_fg_in-T_water_out)-math.log(T_fg_out-T_water_in)) - \
               m_fg*(h_fg_in-h_fg_out))/1000

    #迭代收敛后求空预
    def airheat(self, T_fg_in, T_air_in, m_fg, m_air):
        p_air = self._p_amb
        p_fg = self._p_flue_gas
        k = self._HTC_AH
        HXA = self._HXA_ah
        flue_gas_name = self._flue_gas_name

        myroot = optimize.fsolve(self._f_ah , T_fg_in-100,
                                args=(m_air,p_air,T_air_in,m_fg,p_fg,T_fg_in,k,HXA,flue_gas_name)) #求T_fg_out(T_fg6)
        T_fg_out = myroot[0]
        h_fg_in = CP.PropsSI('H', 'T', T_fg_in+273.15, 'P', p_fg, flue_gas_name)
        h_fg_out = CP.PropsSI('H', 'T', T_fg_out+273.15, 'P', p_fg, flue_gas_name)
        Q = m_fg*(h_fg_in-h_fg_out)
        h_air_in = CP.PropsSI('H', 'T', T_air_in+273.15, 'P', p_air, "REFPROP::air")
        h_air_out = Q/m_air + h_air_in
        T_air_out = CP.PropsSI('T', 'H', h_air_out, 'P', p_air, "REFPROP::air") - 273.15 # T_air_out
        
        return Q, T_fg_out, T_air_out

    def _f_ah(self, T_fg_o,    m_air,p_air,T_air_in,m_fg,p_fg,T_fg_in,k,HXA,flue_gas_name):
        T_fg_out = T_fg_o[0]
        h_fg_in = CP.PropsSI('H', 'T', T_fg_in+273.15, 'P', p_fg, flue_gas_name)
        h_fg_out = CP.PropsSI('H', 'T', T_fg_out+273.15, 'P', p_fg, flue_gas_name)
        h_air_in = CP.PropsSI('H', 'T', T_air_in+273.15, 'P', p_air, "REFPROP::air")
        h_air_out = m_fg/m_air*(h_fg_in-h_fg_out)+h_air_in
        T_air_out = CP.PropsSI('T', 'H', h_air_out, 'P', p_air, "REFPROP::air") - 273.15
        a = (k*HXA*(T_fg_in-T_air_out-T_fg_out+T_air_in)/(math.log(T_fg_in-T_air_out)-math.log(T_fg_out-T_air_in)) - \
               m_fg*(h_fg_in-h_fg_out))/1000
        return a

    def energy_analysis(self, ):
        #高压缸出口蒸汽(再热前蒸汽)
        Ta=self._T_water_reheat_in
        pa=self._p_water_reheat_in
        sa=CP.PropsSI('S', 'T', Ta+273.15, 'P', pa, "REFPROP::water")
        ha=CP.PropsSI('H', 'T', Ta+273.15, 'P', pa, "REFPROP::water")

        #再热后蒸汽
        Tb=self._T_water_superheat
        pb=pa
        hb=CP.PropsSI('H', 'T', Tb+273.15, 'P', pb, "REFPROP::water")
        sb=CP.PropsSI('S', 'T', Tb+273.15, 'P', pb, "REFPROP::water")

        #低压缸出口乏汽
        sc=sb
        pc=self._p_stream_exhaust
        hc=CP.PropsSI('H', 'S', sc, 'P', pc, "REFPROP::water")
        Tc=CP.PropsSI('T', 'S', sc, 'P', pc, "REFPROP::water")-273.15

        #无再热的低压缸出口乏汽
        Tc1=Tc
        sc1=sa
        hc1=CP.PropsSI('H', 'S', sc1, 'T', Tc1+273.15, "REFPROP::water")
        pc1=CP.PropsSI('P', 'S', sc1, 'T', Tc1+273.15, "REFPROP::water")

        #eff=(hb-hc)/(hb-hc1) 
        eff=((hb-hc)-(ha-hc1))/(hb-ha) #替代再热量的效率

        return eff
      


    def flue_gas_parameters(self, flue_gas_composition):
        #锅炉烟气
        total_mole_frac = flue_gas_composition["co2"] + \
                          flue_gas_composition["n2"] + \
                          flue_gas_composition["o2"] + \
                          flue_gas_composition["h2o"] + \
                          flue_gas_composition["co"] 
        co2_mole_frac = flue_gas_composition["co2"]/total_mole_frac
        n2_mole_frac = flue_gas_composition["n2"]/total_mole_frac
        o2_mole_frac = flue_gas_composition["o2"]/total_mole_frac
        h2o_mole_frac = flue_gas_composition["h2o"]/total_mole_frac
        co_mole_frac = flue_gas_composition["co"]/total_mole_frac
        flue_gas_composition = {}
        flue_gas_composition["co2"] = co2_mole_frac
        flue_gas_composition["n2"] = n2_mole_frac
        flue_gas_composition["o2"] = o2_mole_frac
        flue_gas_composition["h2o"] = h2o_mole_frac
        flue_gas_composition["co"] = co_mole_frac

        fluid = self.get_flue_gas_bo_refprop_name(flue_gas_composition)
        results={}
        results["flue_gas_composition"] = flue_gas_composition
        results["flue_gas_name"] = fluid

        return results

    def get_flue_gas_bo_refprop_name(self, flue_gas_composition):
        fluid = f'REFPROP::co2[{flue_gas_composition["co2"]}]&\
                nitrogen[{flue_gas_composition["n2"]}]&\
                oxygen[{flue_gas_composition["o2"]}]&\
                water[{flue_gas_composition["h2o"]}]&\
                co[{flue_gas_composition["co"]}]'.replace(" ", "")
        return fluid

    def _boiler_standard(self):
        parameters = dict()
        flue_gas_composition = dict()
        flue_gas_composition["co2"] = 0.1327
        flue_gas_composition["n2"] = 0.7737
        flue_gas_composition["o2"] = 0.018
        flue_gas_composition["h2o"] = 0.0641
        flue_gas_composition["co"] = 0.005
        #flue_gas_composition_boiler["so2"] = 0.002
        #flue_gas_composition_boiler["no"] = 0.0037

        parameters["flue_gas_composition"] = flue_gas_composition
        parameters["p_flue_gas"] = 101325
        parameters["T_combustion"] = 1900
        parameters["T_flue_gas_exhaust"] = 138
        parameters["m_coal"] = 37.9
        parameters["coal_air_ratio"] = 11.307
        parameters["ash_fraction"] = 0.104
        parameters["p_amb"]=101325
        parameters["T_amb"]=25
        parameters["T_water_superheat"]=538
        parameters["T_water_supply"]=251
        parameters["p_water_supply"]=190e5
        parameters["m_water_supply"]=334
        parameters["T_water_reheat_in"]=334
        parameters["p_water_reheat_in"]=38e5
        parameters["m_water_reheat_total"]=300
        parameters["T_water_eco_out"]=288
        parameters["T_water_superheater_l_out"]=377
        parameters["HTC_EHS"] =850
        parameters["HTC_SH_H"] =850
        parameters["HTC_RH"] =850
        parameters["HTC_SH_L"] =850
        parameters["HTC_ECO"] =850
        parameters["HTC_AH"] =850

        boiler = Boiler_Standard(parameters)
        r = 1
        results = boiler.solve(r)

        return results

if __name__ == '__main__':
    parameters = dict()
    flue_gas_composition = dict()
    flue_gas_composition["co2"] = 0.1327
    flue_gas_composition["n2"] = 0.7737
    flue_gas_composition["o2"] = 0.018
    flue_gas_composition["h2o"] = 0.0641
    flue_gas_composition["co"] = 0.005
    #flue_gas_composition_boiler["so2"] = 0.002
    #flue_gas_composition_boiler["no"] = 0.0037

    parameters["flue_gas_composition"] = flue_gas_composition
    parameters["p_flue_gas"] = 101325
    parameters["T_combustion"] = 1900
    parameters["coal_air_ratio"] = 11.307
    parameters["ash_fraction"] = 0.104
    parameters["p_amb"]=101325
    parameters["T_amb"]=25
    parameters["T_water_superheat"]=538
    parameters["T_water_supply"]=251
    parameters["p_water_supply"]=190e5
    parameters["m_water_supply"]=334
    parameters["T_water_reheat_in"]=334
    parameters["p_water_reheat_in"]=38e5
    parameters["m_water_reheat_total"]=300
    #parameters["T_water_eco_out"]=288
    #parameters["T_water_superheater_l_out"]=377
    parameters["HTC_EHS"] =850
    parameters["HTC_SH_H"] =850
    parameters["HTC_RH"] =850
    parameters["HTC_SH_L"] =850
    parameters["HTC_ECO"] =850
    parameters["HTC_AH"] =850
    parameters["p_stream_exhaust"]=0.043e5

    boiler = Boiler(parameters)
    inputs = {}
    inputs["reheat_proportion"] = 0.5849656451514447   # 0.4 ~ 1
    inputs["HXA_sh_h"] = 525.4394480523027   # 443.59(标况下面积) ~ 600
    inputs["HXA_rh"] = 365.60897676395496     # 250 ~ 534.18(标况下面积)
    results = boiler.solve(inputs)
    print(results)