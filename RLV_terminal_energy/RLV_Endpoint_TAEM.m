function output = RLV_Endpoint_TAEM(input)
% 两阶段 TAEM 目标：最短时间到达终端点（phase2 末时刻）
output.objective = input.phase(2).finaltime;


x1f = input.phase(1).finalstate;
x2i = input.phase(2).initialstate;
t1f = input.phase(1).finaltime;
t2i = input.phase(2).initialtime;
d = x2i - x1f;
d(6) = atan2(sin(d(6)), cos(d(6)));
output.eventgroup(1).event = [t2i - t1f, d];

% 防止第二阶段时长塌缩到 0
t2f = input.phase(2).finaltime;
output.eventgroup(2).event = t2f - t2i;
end
