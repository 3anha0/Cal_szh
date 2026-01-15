import os
import sys
CaLRepo = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
# print(CaLRepo)
sys.path.append(f"{CaLRepo}/utilities/")

import math
import numpy as np
import CoolProp.CoolProp as CP

class Boiler_Standard(object):
    def __init__(self, parameters)-> None:

        flue_gas_parameters = self.flue_gas_parameters(parameters["flue_gas_composition"])
        self._flue_gas_composition = flue_gas_parameters["flue_gas_composition"]
        self._flue_gas_name = flue_gas_parameters["flue_gas_name"]

        self._p_flue_gas = parameters["p_flue_gas"]
        self._T_combustion = parameters["T_combustion"]
        self._T_flue_gas_exhaust = parameters["T_flue_gas_exhaust"] #
        self._m_coal = parameters["m_coal"]
        self._coal_air_ratio = parameters["coal_air_ratio"]
        self._m_air = self._m_coal*self._coal_air_ratio
        self._ash_fraction = parameters["ash_fraction"]
        self._m_ash = self._m_coal*self._ash_fraction
        self._m_flue_gas = self._m_air + self._m_coal - self._m_ash
        self._p_amb = parameters["p_amb"]
        self._T_amb = parameters["T_amb"]
        
        self._T_water_superheat = parameters["T_water_superheat"]
        self._T_water_supply = parameters["T_water_supply"]
        self._p_water_supply = parameters["p_water_supply"]
        self._m_water_supply = parameters["m_water_supply"]

        self._T_water_reheat_in = parameters["T_water_reheat_in"]
        self._p_water_reheat_in = parameters["p_water_reheat_in"]
        self._m_water_reheat_total = parameters["m_water_reheat_total"]
        #self._reheat_proportion_boiler = parameters["reheat_proportion_boiler"]  #锅炉再热比例
        #self._m_water_reheat_boiler = self._m_water_reheat_total*self._reheat_proportion_boiler
        #self._m_water_reheat_carb = self._m_water_reheat_total - self._m_water_reheat_boiler

        #水侧各流股温度
        self._T_water_0 = self._T_water_supply
        self._T_water_1 = parameters["T_water_eco_out"]
        self._T_water_2 = CP.PropsSI('T', 'P', self._p_water_supply, 'Q', 1, "REFPROP::water")-273.15+0.0001 #沸点 Q=1代表干度为1
        self._T_water_3 = parameters["T_water_superheater_l_out"]
        self._T_water_4 = self._T_water_superheat

        #换热系数
        self._HTC_EHS = parameters["HTC_EHS"] #蒸发受热面
        self._HTC_SH_H = parameters["HTC_SH_H"] #高过
        self._HTC_RH = parameters["HTC_RH"] #再热器
        self._HTC_SH_L = parameters["HTC_SH_L"] #低过
        self._HTC_ECO = parameters["HTC_ECO"] #省煤器
        self._HTC_AH = parameters["HTC_AH"] #空预


    def solve(self, r):
        results = {}
        
        #results["flue_gas_name"] = self._flue_gas_name
        results["m_water_supply"] = self._m_water_supply
        results["m_water_reheat"] = self._m_water_reheat_total*r
        results["T_water_0"] = self._T_water_0
        results["T_water_1"] = self._T_water_1
        results["T_water_2"] = self._T_water_2
        results["T_water_3"] = self._T_water_3
        results["T_water_4"] = self._T_water_4
        results["m_coal"] = self._m_coal
        results["m_flue_gas"] = self._m_flue_gas
        results["T_fg0"] = self._T_combustion

        #蒸发受热面
        Q_evaporation_hs, T_fg1, lmtd_evaporation_hs, HXA_evaporation_hs = \
                    self.heating_surface(results["T_fg0"], self._T_water_1, self._T_water_2, self._HTC_EHS)

        #高过
        Q_superheater_h, T_fg2, lmtd_superheater_h, HXA_superheater_h = \
                    self.heating_surface(T_fg1, self._T_water_3, self._T_water_4, self._HTC_SH_H)

        #再热器
        Q_reheater, T_fg3, lmtd_reheater, HXA_reheater= \
                    self.reheater(T_fg2, self._T_water_reheat_in, self._T_water_superheat, r)

        #低过
        Q_superheater_l, T_fg4, lmtd_superheater_l, HXA_superheater_l = \
                    self.heating_surface(T_fg3, self._T_water_2, self._T_water_3, self._HTC_SH_L)
        
        #省煤器
        Q_economizer, T_fg5, lmtd_economizer, HXA_economizer = \
                    self.heating_surface(T_fg4, self._T_water_0, self._T_water_1, self._HTC_ECO)

        #空预
        Q_air_heat, T_air_out, lmtd_air_heat, HXA_air_heat = \
                    self.air_heater(T_fg5, self._T_flue_gas_exhaust, self._T_amb, self._HTC_AH)

        results["T_fg1"] = T_fg1          
        results["T_fg2"] = T_fg2
        results["T_fg3"] = T_fg3
        results["T_fg4"] = T_fg4
        results["T_fg5"] = T_fg5
        results["T_fg6"] = self._T_flue_gas_exhaust
        results["T_air_in"] = self._T_amb
        results["T_air_hot"] = T_air_out

        results["Q_ehs"] = Q_evaporation_hs  
        results["Q_sh_h"] = Q_superheater_h
        results["Q_rh"] = Q_reheater 
        results["Q_sh_l"] = Q_superheater_l    
        results["Q_eco"] = Q_economizer        
        results["Q_ah"] = Q_air_heat   

        results["HXA_ehs"] = HXA_evaporation_hs  
        results["HXA_sh_h"] = HXA_superheater_h
        results["HXA_rh"] = HXA_reheater
        results["HXA_sh_l"] = HXA_superheater_l        
        results["HXA_eco"] = HXA_economizer
        results["HXA_ah"] = HXA_air_heat

        results["lmtd_ehs"] = lmtd_evaporation_hs                    
        results["lmtd_sh_h"] = lmtd_superheater_h
        results["lmtd_rh"] = lmtd_reheater
        results["lmtd_sh_l"] = lmtd_superheater_l
        results["lmtd_eco"] = lmtd_economizer
        results["lmtd_ah"] = lmtd_air_heat

        

        return results

    def heating_surface(self, T_fg_in,  T_water_in, T_water_out, HTC):
        p_water = self._p_water_supply
        m_water = self._m_water_supply
        p_fg = self._p_flue_gas
        m_fg = self._m_flue_gas
        h_water_in = CP.PropsSI('H', 'T', T_water_in+273.15, 'P', p_water, "REFPROP::water")
        h_water_out = CP.PropsSI('H', 'T', T_water_out+273.15, 'P', p_water, "REFPROP::water")
        Q = m_water*(h_water_out-h_water_in) #换热器负荷
        flue_gas_name = self._flue_gas_name
        h_fg_in = CP.PropsSI('H', 'T', T_fg_in+273.15, 'P', p_fg, flue_gas_name)
        h_fg_out = h_fg_in - Q/m_fg
        T_fg_out = CP.PropsSI('T', 'H', h_fg_out, 'P', p_fg, flue_gas_name)-273.15
        deltaT1 = T_fg_in-T_water_out
        deltaT2 = T_fg_out-T_water_in
        lmtd = (deltaT1-deltaT2)/(math.log(deltaT1)-math.log(deltaT2)) #对数平均温差
        HXA = Q/(lmtd*HTC) #换热面积

        return Q, T_fg_out, lmtd, HXA

    def reheater(self, T_fg_in, T_water_in, T_water_out, r):
        p_water = self._p_water_reheat_in
        p_fg = self._p_flue_gas
        m_fg = self._m_flue_gas
        h_water_in = CP.PropsSI('H', 'T', T_water_in+273.15, 'P', p_water, "REFPROP::water")
        h_water_out = CP.PropsSI('H', 'T', T_water_out+273.15, 'P', p_water, "REFPROP::water")
        m_water = r*self._m_water_reheat_total
        Q_reheater = m_water*(h_water_out-h_water_in) #再热器负荷
        flue_gas_name = self._flue_gas_name
        H_fg_out = CP.PropsSI('H', 'T', T_fg_in+273.15, 'P', p_fg, flue_gas_name)*m_fg - Q_reheater
        h_fg_out = H_fg_out/m_fg
        T_fg_out = CP.PropsSI('T', 'H', h_fg_out, 'P', p_fg, flue_gas_name)-273.15
        deltaT1 = T_fg_in-T_water_out
        deltaT2 = T_fg_out-T_water_in
        lmtd = (deltaT1-deltaT2)/(math.log(deltaT1)-math.log(deltaT2)) 
        HXA = Q_reheater/(lmtd*self._HTC_RH) 
        #Q_water_reheat_total = self._m_water_reheat_total*(h_water_out-h_water_in)
        #r = Q_reheater/Q_water_reheat_total

        return Q_reheater, T_fg_out, lmtd, HXA

    def air_heater(self, T_fg_in, T_fg_out, T_air_in, HTC):
        p_fg = self._p_flue_gas
        m_fg = self._m_flue_gas
        p_air = self._p_amb
        m_air = self._m_air
        flue_gas_name = self._flue_gas_name
        h_fg_in = CP.PropsSI('H', 'T', T_fg_in+273.15, 'P', p_fg, flue_gas_name)
        h_fg_out = CP.PropsSI('H', 'T', T_fg_out+273.15, 'P', p_fg, flue_gas_name)
        Q = m_fg*(h_fg_in-h_fg_out)
        H_air_out = CP.PropsSI('H', 'T', T_air_in+273.15, 'P', p_air, "REFPROP::air")*m_air + Q
        h_air_out = H_air_out/m_air
        T_air_out = CP.PropsSI('T', 'H', h_air_out, 'P', p_air, "REFPROP::air")-273.15
        deltaT1 = T_fg_in-T_air_out
        deltaT2 = T_fg_out-T_air_in
        lmtd =  (deltaT1-deltaT2)/(math.log(deltaT1)-math.log(deltaT2))
        HXA = Q/(lmtd*HTC)

        return Q, T_air_out, lmtd, HXA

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
    parameters["T_flue_gas_exhaust"] = 138
    parameters["m_coal"] = 37.9
    parameters["coal_air_ratio"] = 11.307
    parameters["ash_fraction"] = 0.104
    parameters["p_amb"]=101325
    parameters["T_amb"]=28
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
    print(results)

    