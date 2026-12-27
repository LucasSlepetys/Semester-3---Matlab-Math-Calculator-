function LaplaceTools(~,solver)
%LAPLACETOOLS  Compatibility entry for the original Laplace commands.
% Run Math3 for the common subject / topic / task window.
% The three original callable calculation APIs remain available.
if nargin<2,solver=@LaplaceTransform;end
Math3('LT',solver);
end
