function output = RLV_Endpoint_Reentry(input)
% 单阶段再入段目标：最短时间到达 TAEM 交接状态
output.objective = input.phase(1).finaltime;
end
