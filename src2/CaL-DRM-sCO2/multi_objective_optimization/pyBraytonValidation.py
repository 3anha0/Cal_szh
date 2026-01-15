from pathlib import Path  
import sys
CaLRepo = Path.cwd().parent.parent.parent
# print(CaLRepo)
sys.path.append(f"{CaLRepo}/utilities/")

import math
import numpy as np
import CoolProp.CoolProp as CP

M_cao = 56e-3  # kg/mol
M_caco3 = 100e-3  # kg/mol
M_co2 = 44e-3  # kg/mol

class Braytonvalidation(object):
    def __init__(self, parameters) -> None:
        self._isentropic_eff_comp = parameters["isentropic_eff_comp"]     #压缩机等熵效率
        self._isentropic_eff_turb = parameters["isentropic_eff_turb"]     #透平等熵效率
        self._mechanical_eff = parameters["mechanical_eff"]               #机械效率
        self._delta_T_HEX = parameters["delta_T_HEX"]  #最小换热温差
        self._HEX_loss_eff = parameters["HEX_loss_eff"]  #换热损失

    def solve(self):

        T_A = 304.7-273.15
        p_A = 7.662e6
        T_B = 509.6-273.15
        p_B = 9.338e6
        p_2 = 9.432e6
        T_3 = 396.4-273.15
        
        results={}

        results["T_A"]=T_A
        results["p_A"]=p_A
        results["T_B"]=T_B
        results["p_B"]=p_B

        #Compressor  入A  出2
        compressor = self.compressor(T_A,    #T_in
                                p_A,       #p_in
                                p_2)        #p_out
        T_2 = compressor["T_out"]

        #Cooler 入1 出A
        T_1 = T_2+self._delta_T_HEX
        cooler = self.cooler(T_1,T_A,p_A/0.99,p_A)
        p_1 = cooler["p_in"]
        self.q_cooler = cooler["q"]

        #Tuebine 入B 出4
        p_4 = p_1/0.99
        turbine = self.turbine(T_B,p_B,p_4)
        T_4 = turbine["T_out"]

        #Heat_recovery  
        heat_recovery = self.heat_recovery(T_2,T_3,T_4,T_1,p_2,p_4,p_1)
        p_3 = heat_recovery["p_cold_out"]

        #Heater 入3 出B
        heater = self.heater(T_3,T_B,p_3,p_B)

        results["p_1"] = p_1
        results["p_2"] = p_2
        results["p_3"] = p_3
        results["p_4"] = p_4

        results["T_1"] = T_1
        results["T_2"] = T_2
        results["T_3"] = T_3
        results["T_4"] = T_4
        
        results["comp"] = compressor
        results["turbine"] = turbine
        results["cooler"] = cooler
        results["heater"] = heater
        results["heat_recovery"] = heat_recovery
        
        #Turbine

        return results
    
    def compressor(self, T_in, p_in, p_out):
        h_in = CP.PropsSI('H', 'T', T_in+273.15, 'P', p_in, "CO2")
        s_in = CP.PropsSI('S', 'T', T_in+273.15, 'P', p_in, "CO2")
        h_out_ideal = CP.PropsSI('H', 'S', s_in, 'P', p_out, "CO2")
        h_out = h_in+(h_out_ideal-h_in)/self._isentropic_eff_comp
        w = (h_out-h_in)/self._mechanical_eff
        energy_lost = w*(1-self._mechanical_eff*self._isentropic_eff_comp)
        T_out = CP.PropsSI('T', 'H', h_out, 'P', p_out, "CO2")-273.15
        s_out = CP.PropsSI('S', 'H', h_out, 'P', p_out, "CO2")
        results = {}
        results["T_in"] = T_in 
        results["T_out"] = T_out 
        results["p_in"] = p_in
        results["p_out"] = p_out
        results["h_in"] = h_in
        results["s_in"] = s_in
        results["h_out"] = h_out
        results["s_out"] = s_out
        results["w"] = w
        results["energy_lost"] = energy_lost
        return results
          
    def turbine(self, T_in, p_in, p_out):
        results = {}
        h_in = CP.PropsSI('H', 'T', T_in+273.15, 'P', p_in, "CO2")
        s_in = CP.PropsSI('S', 'T', T_in+273.15, 'P', p_in, "CO2")
        h_out_ideal = CP.PropsSI('H', 'S', s_in, 'P', p_out, "CO2")
        h_out = h_in+(h_out_ideal-h_in)*self._isentropic_eff_turb
        w = (h_out-h_in)*self._mechanical_eff       #  J/kg
        e_lost_turbine = h_out_ideal-h_in-w
        T_out = CP.PropsSI('T', 'H', h_out, 'P', p_out, "CO2")-273.15
        s_out = CP.PropsSI('S', 'H', h_out, 'P', p_out, "CO2")
        results["T_in"] = T_in
        results["T_out"] = T_out 
        results["p_in"] = p_in
        results["p_out"] = p_out
        results["h_out"] = h_out
        results["s_out"] = s_out
        results["w"] = -w
        results["energy_lost"] = -e_lost_turbine
        return results        

    def heater(self, T_in, T_out, p_in,p_out):
        results = {}
        results["T_in"] = T_in
        results["T_out"] = T_out
        results["p_in"] = p_in
        results["p_out"] = p_out
        results["h_in"] = CP.PropsSI('H', 'T', T_in+273.15, 'P', p_in, "CO2")
        results["s_in"] = CP.PropsSI('S', 'T', T_in+273.15, 'P', p_in, "CO2")
        results["h_out"] = CP.PropsSI('H', 'T', T_out+273.15, 'P', p_out, "CO2")
        results["s_out"] = CP.PropsSI('S', 'T', T_out+273.15, 'P', p_out, "CO2")
        results["q"] = results["h_out"]-results["h_in"]
        return results

    def heat_recovery(self,T_cold_in,T_cold_out,T_hot_in,T_hot_out,p_cold_in,p_hot_in,p_hot_out): 

        h_hot_out = CP.PropsSI('H', 'T', T_hot_out+273.15,  'P', p_hot_out, "CO2") 
        h_hot_in = CP.PropsSI('H', 'T', T_hot_in+273.15,  'P', p_hot_in, "CO2") 

        heat_exchange_hot = h_hot_in-h_hot_out
        heat_exchange_cold = heat_exchange_hot*self._HEX_loss_eff 

        h_cold_in = CP.PropsSI('H', 'T', T_cold_in+273.15,  'P', p_cold_in, "CO2") 
        h_cold_out = h_cold_in+heat_exchange_cold
        p_cold_out = CP.PropsSI('P', 'T', T_cold_out+273.15, 'H', h_cold_out, "REFPROP::CO2") 

        results = {}
        results["T_hot_in"] = T_hot_in
        results["T_hot_out"] = T_hot_out 
        results["T_cold_in"] = T_cold_in
        results["T_cold_out"] = T_cold_out
        results["p_hot_in"] = p_hot_in
        results["p_hot_out"] = p_hot_out
        results["p_cold_in"] = p_cold_in
        results["p_cold_out"] = p_cold_out
        results["q"] = heat_exchange_hot
        results["heat_lost"] = heat_exchange_hot-heat_exchange_cold

        return results

    def cooler(self,T_in,T_out,p_in,p_out):
        results = {}
        results["T_in"] = T_in
        results["T_out"] = T_out
        results["p_in"] = p_in
        results["p_out"] = p_out
        results["h_in"] = CP.PropsSI('H', 'T', T_in+273.15, 'P', p_in, "CO2")
        results["s_in"] = CP.PropsSI('S', 'T', T_in+273.15, 'P', p_in, "CO2")
        results["h_out"] = CP.PropsSI('H', 'T', T_out+273.15, 'P', p_out, "CO2")
        results["s_out"] = CP.PropsSI('S', 'T', T_out+273.15, 'P', p_out, "CO2")
        results["q"] = results["h_in"]-results["h_out"]
        
        return results

if __name__ == '__main__':
    parameters = dict() 
    parameters["isentropic_eff_comp"] = 0.6  #压缩机等熵效率
    parameters["isentropic_eff_turb"] = 0.8 #透平等熵效率
    parameters["mechanical_eff"] = 0.98   #机械效率
    parameters["delta_T_HEX"] = 8 #℃ 
    parameters["HEX_loss_eff"] = 1
    
    Brayton = Braytonvalidation(parameters)

    results = Brayton.solve()
    print(results)
