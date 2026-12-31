function data = chen_map12()
t=load(fullfile(fileparts(mfilename('fullpath')),'map12.mat'));
map_size=t.map_size; IOT_pos=t.IOT_pos; miu=t.miu; sigma=t.sigma;
bulid_xyz=t.bulid_xyz; map_step=t.map_step; populations_risk=t.populations_risk; road_risk=t.road_risk;
data.alpha_trace = 60/360*(2*pi); % 偏航角
data.beta_trace = 45/360*(2*pi); % 仰俯角
data.map_size=map_size;
data.P_crash = 3.42 * 10e-4; % 失控概率
data.S_hit=0.0188; % m^2 撞击面积
data.R_I = 0.3;  % 阻力系数
data.R_vf = 0.27; % 汽车风险
data.alpha=10^6; % J 致死动能
data.beta = 100; % J
data.S_c = 0.5 ; % 遮蔽系数
data.g = 9.8 ; % m/s^2
data.IOT_pos=IOT_pos;
data.m = 1380 ; % g (DJI Phantom4)
data.rou_a = 1225 ; % g/m^3(大气密度)
data.miu = miu; % 楼高分布参数
data.sigma = sigma; % 楼高分布参数

data.v=20; % 20m/s
S=[1 1];E=[49 49]; % 起点终点
data.S = S;
data.E = E;
data.minh=bulid_xyz;
data.maxh=141;
Bound = E(1)-S(1);
dim = Bound*2;
data.Bound = Bound;
data.map_step=map_step;
data.populations_risk=populations_risk;
data.road_risk=road_risk;
%% pre-cal
ystep = 3;
pbase = ystep+1;
for i = 1:2*ystep+1
    pi = i - pbase;
    can=[];
    for j = -ystep:1:ystep
        if acos([1,pi]*[1,j]'/sqrt(1+pi^2)/sqrt(1+(j)^2))<=data.alpha_trace
            can=[can j];
        end
    end
    canselect{i}=can;
end
data.canselect = canselect;
data.canselectp = pbase;
%%
data.lb = [ones(1,dim/2-1).*-1 ones(1,dim/2+1).*0];
data.ub = [ones(1,dim/2-1).*ystep ones(1,dim/2+1).*1];
data.dim = dim;
end
