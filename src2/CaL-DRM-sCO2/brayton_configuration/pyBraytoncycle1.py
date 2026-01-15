import os
import sys
CaLRepo = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
# print(CaLRepo)
sys.path.append(f"{CaLRepo}/utilities/")

import math
import numpy as np
import CoolProp.CoolProp as CP
from Cp0massWrapper import Cp0mass_Wrapper

M_cao = 56e-3  # kg/mol
M_caco3 = 100e-3  # kg/mol
M_co2 = 44e-3  # kg/mol

class Braytoncycle(object):
    def __init__(self, parameters) -> None:
        self._isentropic_eff_comp = parameters["isentropic_eff_comp"]     #压缩机等熵效率
        self._isentropic_eff_turb = parameters["isentropic_eff_turb"]     #透平等熵效率
        self._mechanical_eff = parameters["mechanical_eff"]               #机械效率
        self._delta_T_HEX = parameters["delta_T_HEX"]  #最小换热温差
        self._HEX_loss_eff = parameters["HEX_loss_eff"]  #换热损失
        self._p_bray_L = parameters["p_bray_L"]      #低压
        self._p_amb = parameters["p_amb"]
        self._T_amb = parameters["T_amb"]
        self._T_L = parameters["T_L"]  #低温
        self._carbonator_eff = parameters["carbonator_eff"]
        self._T_carb = parameters["T_carb"]
        self._p_carb = parameters["p_carb"] 
        self._Q = parameters["Q"]

    def solve(self, inputs):
        self._p_bray_H = inputs["p_bray_H"]      #高压
        self._p_bray_MH = inputs["p_bray_MH"]    #中高压
        self._p_bray_ML = inputs["p_bray_ML"]    #中低压
        self._T_M = inputs["T_M"]  #中温
        a = inputs["split_ratio"]
        b = 1 - inputs["split_ratio"]
        results = {}
        results["delta_T_HEX"] = self._delta_T_HEX
        results["T_L"] = self._T_L
        results["p_L"] = self._p_bray_L
        results["p_ML"] = inputs["p_bray_ML"]
        results["p_MH"] = inputs["p_bray_MH"]
        results["p_H"] = inputs["p_bray_H"]
        results["T_M"] = inputs["T_M"]
        results["split_ratio"] = a 

        #Basic input data
        initialvalue = self.initialvalue()
        results["initialvalue"] = initialvalue

        #Turbine1 is the starting point  入：高温高压1  出：中高温中高压2
        turbine_1 = self.turbine(self._T_carb-self._delta_T_HEX,    #T_in
                                        self._p_bray_H,             #p_in
                                        self._p_bray_MH)            #p_out
        results["Turbine_1"] = turbine_1

        #heater2(carb)  入： 中高温中高压2   出：高温中高压3
        T_heater2_in=results["Turbine_1"]["T_out"]
        heater_2=self.heater(T_heater2_in,                       #T_in
                                self._T_carb-self._delta_T_HEX,  #T_out
                                self._p_bray_MH)                 #p
        results["Heater_2"] = heater_2

        #Turbine2  入：高温中高压3  出：中高温低压4
        turbine_2 = self.turbine(self._T_carb-self._delta_T_HEX,   #T_in
                                    self._p_bray_MH,               #p_in
                                    self._p_bray_L)                #p_out
        results["Turbine_2"] = turbine_2

        #High heat_recovery   热入：中高温低压4  热出：中温低压5  冷入：中温高压16  冷出：中高温高压17
        T_turb2_out=results["Turbine_2"]["T_out"]
        high_heat_recovery=self.heat_recovery(1,T_turb2_out,   #T_hot_in
                                            self._T_M,         #T_hot_out
                                            self._p_bray_L,    #p_low (hot)
                                            self._p_bray_H)    #p_high (cold)
        results["high_heat_recovery"] = high_heat_recovery

        #heater1(carb) 入：中高温高压17   出：高温高压1
        T_heater1_in = results["high_heat_recovery"]["T_cold_out"]
        heater_1 = self.heater(T_heater1_in,               #T_in
                         self._T_carb-self._delta_T_HEX,   #T_out
                         self._p_bray_H)                   #p
        results["Heater_1"] = heater_1

        #compressor1   入：低温低压10  出：中低温中低压11
        compressor_1 = self.compressor(self._T_L,        #T_in 
                                        self._p_bray_L,  #p_in
                                        self._p_bray_ML) #p_out
        results["Compressor_1"] = compressor_1

        #intercooler   入；中低温中低压11  出：低温中低压12
        T_compressor1_out=results["Compressor_1"]["T_out"]
        intercooler = self.cooler(T_compressor1_out,   #T_in
                                    self._T_L,         #T_out
                                    self._p_bray_ML)   #p
        results["Intercooler"] = intercooler

        #compressor2   入：低温中低压12   出：中低温高压13
        compressor_2 = self.compressor(self._T_L,         #T_in
                                        self._p_bray_ML,  #p_in
                                        self._p_bray_H)   #p_out
        results["Compressor_2"] = compressor_2

        #Low heat_recovery  热入：中温低压5  热出：中低温低压6  冷入：中低温高压13  冷出：中温高压14
        T_low_re_hot_out=results["Compressor_2"]["T_out"] + self._delta_T_HEX
        low_heat_recovery=self.heat_recovery(a,self._T_M,      #T_hot_in
                                         T_low_re_hot_out,     #T_hot_out
                                         self._p_bray_L,       #p_low(hot)
                                         self._p_bray_H)       #p_high(cold)
        results["low_heat_recovery"] = low_heat_recovery

        #Cooler  入；中低温低压7   出：低温低压10
        cooler = self.cooler(T_low_re_hot_out,   #T_in
                                self._T_L,       #T_out
                                self._p_bray_L)  #p
        results["Cooler"] = cooler

        #compressor3  入：中低温低压8  出：中温高压9
        compressor_3 = self.compressor(T_low_re_hot_out,  #T_in
                                        self._p_bray_L,   #p_in
                                        self._p_bray_H)   #p_out
        results["Compressor_3"] = compressor_3

        #mixer  入：中温高压9，中温高压14    出：中温高压15
        mixer = self.mixer(results["low_heat_recovery"]["T_cold_out"],   #T_in_1
                           results["Compressor_3"]["T_out"],             #T_in_2
                           a, b ,self._p_bray_H)                         #p
        results["Mixer"] = mixer               

        #heater3   入：中温高压15  出：中温高压16
        heater_3 = self.heater(results["Mixer"]["T_out"],      #T_in
                              self._T_M-self._delta_T_HEX,     #T_out
                              self._p_bray_H)                  #p
        results["Heater_3"] = heater_3

        heat_in = self._Q
        evaluation_indicators = self.evaluation_indicators(results,heat_in,a)
        results["evaluation_indicators"] = evaluation_indicators

        return results

    def initialvalue(self):
        results = {}
        results["isentropic_eff_comp"] = self._isentropic_eff_comp
        results["isentropic_eff_turb"] = self._isentropic_eff_turb
        results["mechanical_eff"] = self._mechanical_eff
        results["delta_T_HEX"]= self._delta_T_HEX 
        results["T_carb"] = self._T_carb
        results["p_bray_H"] = self._p_bray_H
        results["p_bray_MH"] = self._p_bray_MH
        results["p_bray_L"] = self._p_bray_L
        return results        
        
    def turbine(self, T_in, p_in, p_out):
        results = {}
        h_in = CP.PropsSI('H', 'T', T_in+273.15, 'P', p_in, "REFPROP::co2")
        s_in = CP.PropsSI('S', 'T', T_in+273.15, 'P', p_in, "REFPROP::co2")
        h_out_ideal = CP.PropsSI('H', 'S', s_in, 'P', p_out, "REFPROP::co2")
        h_out = h_in+(h_out_ideal-h_in)*self._isentropic_eff_turb
        w = (h_out-h_in)*self._mechanical_eff       #  J/kg
        e_lost_turbine = h_out_ideal-h_in-w
        T_out = CP.PropsSI('T', 'H', h_out, 'P', p_out, "REFPROP::co2")-273.15
        s_out = CP.PropsSI('S', 'H', h_out, 'P', p_out, "REFPROP::co2")
        results["T_in"] = T_in
        results["T_out"] = T_out 
        results["p_in"] = p_in
        results["p_out"] = p_out
        results["h_out"] = h_out
        results["s_out"] = s_out
        results["w"] = -w
        results["energy_lost"] = -e_lost_turbine
        #results["exergy_lost_turbine"] = (self._T_amb+273.15)*(s_out-s_in)
        #results["ex_co2"]={}
        #results["ex_co2"]["in"]=self.E(t_turbine_in,p_turbine_in)
        #results["ex_co2"]["out"]=self.E(T_out,p_turbine_out)
        return results        

    def heater(self, T_in, T_out, p):
        h_in =CP.PropsSI('H', 'T', T_in+273.15,  'P', p, "REFPROP::co2")
        h_out=CP.PropsSI('H', 'T', T_out+273.15, 'P', p, "REFPROP::co2")
        s_out=CP.PropsSI('S', 'T', T_out+273.15, 'P', p, "REFPROP::co2")
        delta_h=h_in-h_out  #吸热量
        results = {}
        results["T_in"] = T_in
        results["T_out"] = T_out
        results["p"] = p
        results["h_out"] = h_out
        results["s_out"] = s_out
        results["q"] = -delta_h
        a1=T_in+273.15
        a2=T_out+273.15
        results["Process_taste"]=(a1-a2-293.15*math.log(a1/a2))/(a1-a2)
        return results

    def heat_recovery(self,split_ratio,T_hot_in,T_hot_out,p_hot_l,p_cold_h):  #热流为低压，冷流为高压
        T_cold_in = T_hot_out-self._delta_T_HEX  #高压冷流入口温度

        h_hot_in = CP.PropsSI('H', 'T', T_hot_in+273.15,  'P', p_hot_l, "REFPROP::co2") #低压热流入口
        s_hot_in = CP.PropsSI('S', 'T', T_hot_in+273.15,  'P', p_hot_l, "REFPROP::co2") #低压热流入口
        h_hot_out = CP.PropsSI('H', 'T', T_hot_out+273.15, 'P', p_hot_l, "REFPROP::co2") #低压热流出口
        s_hot_out = CP.PropsSI('S', 'T', T_hot_out+273.15, 'P', p_hot_l, "REFPROP::co2") #低压热流出口
        heat_exchange_hot = h_hot_in-h_hot_out
        heat_exchange_cold= heat_exchange_hot*self._HEX_loss_eff/split_ratio
        h_cold_in = CP.PropsSI('H', 'T', T_cold_in+273.15,  'P', p_cold_h, "REFPROP::co2") #高压冷流入口
        s_cold_in = CP.PropsSI('S', 'T', T_cold_in+273.15,  'P', p_cold_h, "REFPROP::co2") #高压冷流入口
        h_cold_out= h_cold_in+heat_exchange_cold  #高压冷流出口
        T_cold_out= CP.PropsSI('T', 'H', h_cold_out,  'P', p_cold_h, "REFPROP::co2")-273.15 #高压冷流出口
        s_cold_out= CP.PropsSI('S', 'T', T_cold_out+273.15, 'P', p_cold_h, "REFPROP::co2")  #高压冷流出口
        results = {}
        results["T_hot_in"] = T_hot_in
        results["T_hot_out"] = T_hot_out 
        results["T_cold_in"] = T_cold_in
        results["T_cold_out"] = T_cold_out
        results["p_hot"] = self._p_bray_L
        results["p_cold"] = self._p_bray_H
        results["h_hot_out"] = h_hot_out
        results["s_hot_out"] = s_hot_out
        results["h_cold_out"] = h_cold_out
        results["s_cold_out"] = s_cold_out
        results["heat_lost"] = heat_exchange_hot-heat_exchange_cold

        return results
    
    def heat_recovery_low(self,T_hot_in,T_cold_in,p_hot_l,p_cold_h):  #热流为低压，冷流为高压
        T_cold_out = T_hot_in-self._delta_T_HEX  #高压冷流出口温度

        h_cold_in = CP.PropsSI('H', 'T', T_cold_in+273.15,  'P', p_cold_h, "REFPROP::co2") #高压冷流入口
        s_cold_in = CP.PropsSI('S', 'T', T_cold_in+273.15,  'P', p_cold_h, "REFPROP::co2") #高压冷流入口
        h_cold_out= CP.PropsSI('H', 'T', T_cold_out+273.15,  'P', p_cold_h, "REFPROP::co2") #高压冷流出口
        s_cold_out= CP.PropsSI('S', 'T', T_cold_out+273.15, 'P', p_cold_h, "REFPROP::co2") #高压冷流出口
        heat_exchange_cold = h_cold_out-h_cold_in
        heat_exchange_hot = heat_exchange_cold/self._HEX_loss_eff
        h_hot_in = CP.PropsSI('H', 'T', T_hot_in+273.15,  'P', p_hot_l, "REFPROP::co2") #低压热流入口
        s_hot_in = CP.PropsSI('S', 'T', T_hot_in+273.15,  'P', p_hot_l, "REFPROP::co2") #低压热流入口
        h_hot_out = h_hot_in-heat_exchange_hot  #低压热流出口
        T_hot_out = CP.PropsSI('T', 'H', h_hot_out,  'P', p_hot_l, "REFPROP::co2")-273.15 #低压热流出口
        s_hot_out = CP.PropsSI('S', 'T', T_hot_out+273.15, 'P', p_hot_l, "REFPROP::co2") #低压热流出口
        results = {}
        results["T_hot_in"] = T_hot_in
        results["T_hot_out"] = T_hot_out 
        results["T_cold_in"] = T_cold_in
        results["T_cold_out"] = T_cold_out
        results["p_hot"] = self._p_bray_L
        results["p_cold"] = self._p_bray_H
        results["h_hot_out"] = h_hot_out
        results["s_hot_out"] = s_hot_out
        results["h_cold_out"] = h_cold_out
        results["s_cold_out"] = s_cold_out
        results["heat_lost"] = heat_exchange_hot-heat_exchange_cold
        return results

    def compressor(self, T_in, p_in, p_out):
        h_in = CP.PropsSI('H', 'T', T_in+273.15, 'P', p_in, "REFPROP::co2")
        s_in = CP.PropsSI('S', 'T', T_in+273.15, 'P', p_in, "REFPROP::co2")
        h_out_ideal = CP.PropsSI('H', 'S', s_in, 'P', p_out, "REFPROP::co2")
        h_out = h_in+(h_out_ideal-h_in)/self._isentropic_eff_comp
        w = (h_out-h_in)/self._mechanical_eff
        energy_lost = w*(1-self._mechanical_eff*self._isentropic_eff_comp)
        T_out = CP.PropsSI('T', 'H', h_out, 'P', p_out, "REFPROP::co2")-273.15
        s_out = CP.PropsSI('S', 'H', h_out, 'P', p_out, "REFPROP::co2")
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
        #results["exergy_lost_compressor"] = (self._T_amb+273.15)*(s_out-s_in)
        #results["ex_co2"]={}
        #results["ex_co2"]["in"]=self.E(T_in,p_in)
        #results["ex_co2"]["out"]=self.E(T_out,p_out)
        return results

    def cooler(self,T_in,T_out,p):
        results = {}
        results["T_in"] = T_in
        results["T_out"] = T_out
        results["p"] = p
        results["h_in"] = CP.PropsSI('H', 'T', T_in+273.15, 'P', p, "REFPROP::co2")
        results["s_in"] = CP.PropsSI('S', 'T', T_in+273.15, 'P', p, "REFPROP::co2")
        results["h_out"] = CP.PropsSI('H', 'T', T_out+273.15, 'P', p, "REFPROP::co2")
        results["s_out"] = CP.PropsSI('S', 'T', T_out+273.15, 'P', p, "REFPROP::co2")
        results["q"] = results["h_in"]-results["h_out"]
        '''
        results["exergy_lost"] =((results["h_cooling_tower_in"]-results["h_cooling_tower_out"])
                                 -(self._T_amb+273.15)*(results["s_cooling_tower_in"]-
                                                        results["s_cooling_tower_out"]))
        results["ex_co2"]={}
        results["ex_co2"]["in"]=self.E(T_in,p)
        results["ex_co2"]["out"]=self.E(T_out,p)
        '''
        return results

    def mixer(self,T_in_1,T_in_2,m1,m2,p):
        results={}
        h_in_1 = CP.PropsSI('H', 'T', T_in_1+273.15, 'P', p, "REFPROP::co2")
        h_in_2 = CP.PropsSI('H', 'T', T_in_2+273.15, 'P', p, "REFPROP::co2")
        h = (h_in_1*m1+h_in_2*m2)/(m1+m2)
        T_out = CP.PropsSI('T', 'H', h,  'P', p, "REFPROP::co2")-273.15
        T_out = (m1*T_in_1+m2*T_in_2)/(m1+m2)
        results["T_in_1"] = T_in_1
        results["T_in_2"] = T_in_2
        results["T_out"] = T_out
        results["p"] = p
        return results

    def evaluation_indicators(self, results, Q, split_ratio):
        eva={}
        eva["carb_lost"] = Q*(1-self._carbonator_eff)
        '''
        eva["h_lost_benchmark"]=(results["High_h_recovery"]["h_lost_recovery"]
                                 +results["Low_h_recovery"]["h_lost_recovery"]
                                 +results["heat_recovery"]["h_lost_heat_recovery"])
        eva["e_lost_benchmark"]=(results["primary_turbine"]["e_lost_turbine"]
                                 +results["secondary_turbine"]["e_lost_turbine"]
                                 +results["primary_compressor"]["e_lost_compressor"]
                                 +results["secondary_compressor"]["e_lost_compressor"])
        eva["lost_benchmark"]=eva["h_lost_benchmark"]+eva["e_lost_benchmark"]
        '''
        
        eva["w_comp"]= (results["Compressor_1"]["w"]+results["Compressor_2"]["w"])*split_ratio + \
                        results["Compressor_3"]["w"]*(1-split_ratio)
        eva["w_turb"]= (results["Turbine_1"]["w"]
                        +results["Turbine_2"]["w"])
        eva["q_carb"]=(results["Heater_1"]["q"]
                       +results["Heater_2"]["q"])

        eva["Q_carb"]=Q*self._carbonator_eff
        eva["mass_flow"]=eva["Q_carb"]/eva["q_carb"]
        eva["Q_heater"] = results["Heater_3"]["q"]*eva["mass_flow"]
        eva["power"]=(eva["w_turb"]-eva["w_comp"])*eva["mass_flow"]
        eva["Ex_Q_carb"] = eva["Q_carb"]*(1-(self._T_amb+273.15)/(self._T_carb+273.15))
        eva["Ex_Q_Waste_Heater"] = eva["Q_heater"]*(1-(self._T_amb+273.15)/(self._T_M+273.15))
        eva["energy_efficiency"]=(eva["power"])/(eva["Q_carb"]+eva["Q_heater"])
        eva["exergy_efficiency"]=(eva["power"])/(eva["Ex_Q_carb"]+eva["Ex_Q_Waste_Heater"])

        return eva


if __name__ == '__main__':
    parameters = dict() 
    parameters["isentropic_eff_comp"] = 0.88  #压缩机等熵效率
    parameters["isentropic_eff_turb"] = 0.92  #透平等熵效率
    parameters["mechanical_eff"] = 0.98   #机械效率
    parameters["delta_T_HEX"] = 15 #℃ 
    parameters["HEX_loss_eff"] = 1
    parameters["T_amb"] = 20  #℃ 
    parameters["p_amb"] = 101325  #pa
    parameters["carbonator_eff"] = 0.99   #碳酸化器效率
    parameters["T_carb"] = 650  #℃
    parameters["p_carb"] = 110892.85714285714 #pa
    parameters["Q"] = 59975749.785247415  # W
    
    parameters["p_bray_L"] = 7.5e6   #pa 低压
    parameters["T_L"] = 32   # ℃
    
    Brayton = Braytoncycle(parameters)
    inputs={}
    inputs["p_bray_H"] = 35e6  #高压
    inputs["p_bray_MH"] = 16460115.232610188  #中高压
    inputs["p_bray_ML"] = 8409083.996922314  #中低压
    inputs["T_M"] = 257.75258976833294  #中温   ℃
    inputs["split_ratio"] = 0.6805927067140988
    results = Brayton.solve(inputs)
    print(results)
