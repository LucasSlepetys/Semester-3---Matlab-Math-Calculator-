function [F,steps,info] = lt3periodic(T,pieces,candidate)
%LT3PERIODIC   One-cycle and repeated Laplace transforms, with hand steps.
%   Press Run for the solver. Enter one period in time t, starting at 0.
%   Each new row replaces the previous formula. The final row ends at T.
%   Use ordinary finite pieces with elementary antiderivatives after
%   multiplication by exp(-s*t), e.g. polynomials, sin, cos, exp and sums.
%   Time parameters are positive. Amplitudes are real. Use exact * products.
%   The graph uses 1 for each free parameter, with no change to the algebra.
%   MATLAB and Symbolic Math Toolbox are required. No other file is needed.
%
%   [F,steps,info] = lt3periodic(3,{0,'2*t';1,'2';2,'0'});
%   [F,steps,info] = lt3periodic('T',{0,'A';'T/3',0});
%   [F,steps,info] = lt3periodic(4,{0,7},'7/s');
%   Optional argument 3 is your candidate repeated transform in s.
%   F is the repeated transform. info.P is for a single copy ending at T.
%   info.verified compares integral and unit-step methods. info.match is
%   true for a proved candidate, false when disproved, [] if unresolved
%   or no candidate supplied. Steps are LaTeX with # headings and ! notes.
%   LT3, slides 6-34. The repeat factor assumes real(s) > 0.
if nargin==0 && nargout==0
    openPeriodic()
    return
end
if nargin<2, error('Enter a period and two-column pieces, or press Run.');end
if nargin<3, candidate=[];end
[F,steps,info]=solvePeriodic(T,pieces,candidate);
end

function openPeriodic()
ink=[.065 .15 .23]; muted=[.28 .36 .43]; teal=[.015 .38 .355];
white=[1 1 1]; pale=[.902 .965 .945]; gray=[.945 .96 .975]; red=[.70 .19 .09];
win=uifigure('Name','LT3   |   Periodic functions','Tag','SDU_LT3_PERIODIC',...
    'Color',white,'Position',[70 65 1140 650],'Visible','off');
movegui(win,'center')
outer=uigridlayout(win,[1 2],'Padding',[0 0 0 0],'ColumnSpacing',0, ...
    'ColumnWidth',{322,'1x'},'BackgroundColor',white);
form=uigridlayout(outer,[13 2],'ColumnWidth',{'1x','1x'},...
    'RowHeight',{27,33,20,33,23,41,20,'1x',30,38,21,34,41},...
    'RowSpacing',6,'ColumnSpacing',10,'Padding',[17 14 17 16],...
    'BackgroundColor',gray);
at(label(form,'LT3    /    Periodic functions',17,ink,true),1,[1 2])
at(button(form,'Ramp and hold',@(~,~)preset(1),white,teal),2,1)
at(button(form,'Gated cosine',@(~,~)preset(2),white,teal),2,2)
at(label(form,'Period   T',13,ink,true),3,[1 2])
periodField=box(form,''); at(periodField,4,[1 2])
periodField.Tooltip='Examples   3, 5/2, T, 2*pi/w. Use a positive period.';
at(label(form,'One cycle of f(t)',14,ink,true),5,[1 2])
note=label(form,'Start at 0. Each formula runs to the next start. The last row ends at T. Include zero intervals.',12,muted,false);
note.WordWrap='on'; at(note,6,[1 2])
at(label(form,'Start time          Formula in t',12,muted,true),7,[1 2])
rows=uigridlayout(form,[1 2],'RowHeight',{34},'ColumnWidth',{78,'1x'},...
    'Padding',[0 0 12 0],'RowSpacing',5,'ColumnSpacing',10, ...
    'Scrollable','on','BackgroundColor',gray);
at(rows,8,[1 2])
at(button(form,'+ Add row',@addRow,white,teal),9,1)
at(button(form,'Remove last',@removeRow,white,muted),9,2)
note=label(form,'Use 2*t, t^2, K, sin(w*t), exp(-t) or pi. Symbols in start times and T are positive.',12,muted,false);
note.WordWrap='on'; at(note,10,[1 2])
at(label(form,'Check my F(s)    /    optional',13,ink,true),11,[1 2])
candidateField=box(form,''); at(candidateField,12,[1 2])
candidateField.Tooltip='Enter just the expression in s for the repeating waveform.';
go=button(form,'Solve',@doSolve,teal,white);go.FontSize=16;
at(go,13,[1 2])
out=uigridlayout(outer,[4 3],'RowHeight',{26,96,32,'1x'}, ...
    'ColumnWidth',{'1x','1x','1x'},'Padding',[17 14 17 12], ...
    'ColumnSpacing',8,'RowSpacing',8,'BackgroundColor',white);
at(label(out,'Laplace transform of the repeating signal',17,ink,true),1,[1 2])
state=label(out,'',13,teal,true);state.HorizontalAlignment='right';at(state,1,3)
answer=uipanel(out,'BackgroundColor',pale,'BorderType','none', ...
    'Scrollable','off');
at(answer,2,[1 3])
tabs=cell(1,3); pages=cell(1,3);
titles={'Integrate','Unit steps','Graph'};
for i=1:3
    tabs{i}=button(out,titles{i},@(~,~)selectPage(i),gray,muted); at(tabs{i},3,i)
    pages{i}=uipanel(out,'BackgroundColor',white,'BorderType','none','Visible','off');
    at(pages{i},4,[1 3])
end
rowBoxes=cell(0,2); results=[]; busy=false; loading=false;
win.Visible='on';
drawnow
preset(1)

    function h=label(parent,txt,fs,col,bold)
        h=uilabel(parent,'Text',txt,'FontSize',fs,'FontColor',col);
        if bold,h.FontWeight='bold';end
    end
    function h=box(parent,value)
        h=uieditfield(parent,'text','Value',value,'FontName','Consolas',...
            'FontSize',15,'FontColor',ink,'BackgroundColor',white,'ValueChangedFcn',@markDirty);
    end
    function h=button(parent,txt,cb,bg,fg)
        h=uibutton(parent,'Text',txt,'ButtonPushedFcn',cb, ...
            'FontSize',13,'FontWeight','bold','BackgroundColor',bg,'FontColor',fg);
    end
    function at(h,r,col)
        h.Layout.Row=r; h.Layout.Column=col;
    end
    function markDirty(~,~)
        if loading || busy || ~isvalid(win),return;end
        state.Text='Edited   /   press Solve';state.FontColor=red;
        results=[];
        delete(answer.Children);
        for ii=1:3,delete(pages{ii}.Children);end
        showText('Press Solve to update the result.',muted)
    end
    function preset(example)
        if busy,return;end
        loading=true;
        candidateField.Value='';
        if example==1
            periodField.Value='3';
            data={'0','2*t';'1','2';'2','0'};
        else
            periodField.Value='2*pi/w';
            data={'0','A*cos(w*t)';'pi/(2*w)','0'};
        end
        delete(rows.Children);rowBoxes=cell(0,2);
        for ii=1:size(data,1),insertRow(data{ii,1},data{ii,2});end
        loading=false;
        doSolve([],[])
    end
    function insertRow(time,expression)
        k=size(rowBoxes,1)+1;
        rows.RowHeight=repmat({34},1,k);
        rowBoxes{k,1}=box(rows,time);at(rowBoxes{k,1},k,1)
        rowBoxes{k,2}=box(rows,expression);at(rowBoxes{k,2},k,2)
    end
    function addRow(~,~)
        if busy,return;end
        insertRow('','')
        markDirty([],[])
        drawnow
        scroll(rows,'bottom')
    end
    function removeRow(~,~)
        if busy || size(rowBoxes,1)<2,return;end
        delete(rowBoxes{end,1});delete(rowBoxes{end,2});
        rowBoxes(end,:)=[];
        rows.RowHeight=repmat({34},1,size(rowBoxes,1));
        markDirty([],[])
    end
    function selectPage(k)
        for ii=1:3
            if ii==k
                pages{ii}.Visible='on';tabs{ii}.BackgroundColor=ink;tabs{ii}.FontColor=white;
            else
                pages{ii}.Visible='off';tabs{ii}.BackgroundColor=gray;tabs{ii}.FontColor=muted;
            end
        end
        if k<3 && ~isempty(results)
            if k==2 && isempty(pages{2}.Children)
                paint(pages{2},results.secondPage,ink,teal)
            else
                redrawPanel(pages{k},false)
            end
        end
        if k==3 && ~isempty(results) && isempty(pages{3}.Children)
            try
                plotCycles(pages{3},results,teal,ink)
            catch
                delete(pages{3}.Children);
                uilabel(pages{3},'Position',[10 10 580 60],'Text','No finite graph for the preview values. Try numeric parameters.','FontColor',muted);
            end
        end
    end
    function showText(msg,color)
        delete(answer.Children)
        paint(answer,{['!' msg]},color,color)
    end
    function doSolve(~,~)
        if busy,return;end
        busy=true; results=[];
        go.Enable='off';go.Text='Solving';state.Text='Calculating';state.FontColor=teal;
        for ii=1:3,delete(pages{ii}.Children);end
        selectPage(1)
        showText('Integrating one cycle and checking the unit steps...',muted)
        drawnow
        try
            data=cellfun(@(h)h.Value,rowBoxes,'UniformOutput',false);
            [value,~,res]=solvePeriodic(periodField.Value,data,candidateField.Value);
            if ~isvalid(win),return;end
            results=res;
            delete(answer.Children)
            state.Text='Calculated';
            if res.verified,state.Text='Methods agree';end
            msg='REPEATED SIGNAL';
            if res.hasCandidate
                if isempty(res.match)
                    msg='YOUR ANSWER   /   Comparison unresolved';state.FontColor=red;
                elseif res.match
                    msg='YOUR ANSWER   /   Equivalent';
                else
                    msg='YOUR ANSWER   /   Different';state.FontColor=red;
                end
            end
            showFormula(answer,['F(s) = ' tex(value)],msg,ink,state.FontColor)
            results.secondPage=res.shiftSteps;
            paint(pages{1},[res.preview res.integralSteps],ink,teal)
        catch err
            if ~isvalid(win),return;end
            state.Text='Check input';state.FontColor=red;
            showText(err.message,red)
            paint(pages{1},{'#How to enter one cycle'; ...
                '!Choose a positive period. Enter a strictly increasing list of times, beginning at 0 and ending before the period.'; ...
                '!Use a separate row for each formula, including any interval on which the signal is zero.';...
                '!Use * for products and exp(-a*s) for delays. Write a frequency as w or omega.'},ink,teal)
        end
        if isvalid(win)
            go.Text='Solve';go.Enable='on';busy=false;
        end
    end
end

function plotCycles(parent,info,teal,ink)
g=uigridlayout(parent,[1 1],'Padding',[6 8 6 6],'BackgroundColor',[1 1 1]);
ax=uiaxes(g,'Color',[1 1 1],'XColor',ink,'YColor',ink,'GridColor',ink,'GridAlpha',.15);
ax.Toolbar.Visible='off';hold(ax,'on');grid(ax,'on');
d=info.edges; f=info.inputs;
v=symvar([d f]);v=v(~has(v,sym('t')));msg='Three periods';
if ~isempty(v)
    d=subs(d,v,ones(size(v))); f=subs(f,v,ones(size(v)));
    msg=['Preview only   /   ' strjoin(arrayfun(@char,v,'UniformOutput',false),' = ') ' = 1'];
end
d=double(d);
if any(~isfinite(d)) || any(diff(d)<=0), error('Check period values.');end
colors={teal,[.80 .33 .10],teal};
for k=1:numel(f)
    x=linspace(d(k),d(k+1),501);
    fn=matlabFunction(f(k),'Vars',sym('t'));
    y=double(fn(x))+zeros(size(x));
    if ~isreal(y)||any(~isfinite(y)), error('Non-real preview.');end
    for j=1:3
        time=x+(j-1)*d(end);
        plot(ax,time,y,'Color',colors{j},'LineWidth',2)
    end
end
for j=1:2,xline(ax,j*d(end),'--','Color',[.49 .56 .64]);end
title(ax,msg,'FontSize',13,'Color',ink,'Interpreter','none')
xlabel(ax,'Time  t'); ylabel(ax,'f(t)'); xlim(ax,[0 3*d(end)])
end

function [F,steps,info]=solvePeriodic(period,pieces,candidate)
t=sym('t'); s=sym('s'); u=sym('u');
T=readExpr(period,'Period','');
if ~positive(T),error('Use a positive period, for example 3, T or 2*pi/w.');end
if ~ismatrix(pieces) || isempty(pieces) || size(pieces,2)~=2
    error('Use two columns, one start time and one formula for each row.')
end
n=size(pieces,1);
d=sym(zeros(1,n+1));d(end)=T;
f=sym(zeros(1,n));
for k=1:n
    if iscell(pieces), a=pieces{k,1};b=pieces{k,2};
    else, a=pieces(k,1);b=pieces(k,2);end
    d(k)=readExpr(a,sprintf('Start %d',k),'');
    f(k)=readExpr(b,sprintf('Formula %d',k),'t');
end
if ~zero(d(1)),error('The first row must start at 0. Add a zero piece if necessary.');end
for k=1:n
    if ~positive(simplify(d(k+1)-d(k)))
        error('Check row %d. Starts must increase and stay below T. Use numeric times if their order depends on parameters.',k)
    end
end
hasCandidate=~isempty(candidate) && ~(isstring(candidate)&&isscalar(candidate)&&strlength(candidate)==0);
if hasCandidate
    candidate=readExpr(candidate,'My F(s)','s');
    names=arrayfun(@char,symvar(candidate),'UniformOutput',false);
    known=arrayfun(@char,symvar([f d s]),'UniformOutput',false);
    extra=setdiff(names,known);
    if ~isempty(extra),error('My F(s) contains an extra variable, %s. Use the same names as in the input.',extra{1});end
end

% Integration. Express each contribution separately before cancellation.
periodText=['T=' tex(T)];
if strcmp(tex(T),'T'),periodText='T>0';end
aSteps={'#1   Integrate each piece of the first cycle',...
    [periodText ',\qquad P(s)=\int_0^{' tex(T) '} f(t)e^{-st}\,dt']};
contrib=sym(zeros(1,n));
for k=1:n
    a=d(k); b=d(k+1); h=f(k); idx=num2str(k);
    lhs=['I_{' idx '}'];
    line=[lhs '=\int_{' tex(a) '}^{' tex(b) '}\left(' tex(h) '\right)e^{-st}\,dt'];
    if zero(h)
        aSteps{end+1}=[line '=0']; %#ok<AGROW>
        continue
    end
    aSteps{end+1}=line; %#ok<AGROW>
    dh=diff(h,t);
    if ~zero(dh) && zero(diff(dh,t))
        aSteps{end+1}=['u=' tex(h) ',\quad du=' tex(dh) '\,dt,\quad dv=e^{-st}\,dt,\quad v=-\frac{e^{-st}}{s}']; %#ok<AGROW>
        aSteps{end+1}=[lhs '=\left[' tex(-h*exp(-s*t)/s) '\right]_{' tex(a) '}^{' tex(b) ...
            '}+\int_{' tex(a) '}^{' tex(b) '}\left(' tex(dh/s) '\right)e^{-st}\,dt']; %#ok<AGROW>
    end
    anti=int(h*exp(-s*t),t);
    if hasSymType(anti,'int') || hasSymType(anti,'piecewise') || ~zero(simplify(diff(anti,t)-h*exp(-s*t)))
        error('No verified elementary antiderivative in row %d. Try polynomial, exponential or sine/cosine pieces.',k)
    end
    upper=simplify(subs(anti,t,b));lower=simplify(subs(anti,t,a));
    contrib(k)=simplify(upper-lower);
    aSteps{end+1}=[lhs '=\left[' tex(anti) '\right]_{' tex(a) '}^{' tex(b) '}']; %#ok<AGROW>
    aSteps{end+1}=[lhs '=\left(' tex(upper) '\right)-\left(' tex(lower) '\right)=' tex(contrib(k))]; %#ok<AGROW>
end
P=simplify(sum(contrib));
aSteps{end+1}='#2   Add the pieces once';
aSteps{end+1}=['P(s)=' signedSum(contrib)];
if n>1,aSteps{end+1}=['P(s)=' tex(P)];end
den=1-exp(-T*s); F=simplify(P/den,'Steps',12);

% Window the first cycle, then use changes of FORMULA (not jump heights).
bSteps={'#1   Keep one copy and switch it off at T',...
    '!H is the unit step. A window turns one formula on at its start and off at its end.'};
window=sym(0); terms={};
for k=1:n
    if zero(f(k)),continue;end
    window=window+f(k)*(heaviside(t-d(k))-heaviside(t-d(k+1)));
    terms{end+1}=['\left(' tex(f(k)) '\right)\left[H(' tex(t-d(k)) ')-H(' tex(t-d(k+1)) ')\right]']; %#ok<AGROW>
end
if isempty(terms),terms={'0'};end
bSteps{end+1}=['f_1(t)=' strjoin(terms,'+')];
bSteps{end+1}='#2   Combine changes at each switch';
bSteps{end+1}='!Use the new formula minus the old one at each start. The formula after the period is zero for this one copy.';
delta=simplify([f sym(0)]-[sym(0) f]);
terms={};
for k=1:n+1
    if zero(delta(k)),continue;end
    terms{end+1}=['\left(' tex(delta(k)) '\right)H(' tex(t-d(k)) ')']; %#ok<AGROW>
end
if isempty(terms),terms={'0'};end
bSteps{end+1}=['f_1(t)=' strjoin(terms,'+')];
bSteps{end+1}='#3   Translate before applying the table';
bSteps{end+1}='u=t-a,\qquad \mathcal{L}\{q(t)H(t-a)\}=e^{-as}\mathcal{L}_u\{q(u+a)\}';
parts=sym(zeros(1,n+1));
canShift=true;
for k=1:n+1
    if zero(delta(k)),continue;end
    local=simplify(subs(delta(k),t,u+d(k)));
    tag=['Q_{' num2str(k) '}(s)'];
    step=['\mathcal{L}\{\left(' tex(delta(k)) '\right)H(' tex(t-d(k)) ')\}'];
    prefix='';
    if k>1, prefix=[tex(exp(-s*d(k))) '\,']; end
    bSteps{end+1}=[tag '=' step '=' prefix '\mathcal{L}_u\{' tex(local) '\}']; %#ok<AGROW>
    base=laplace(local,u,s);
    if hasSymType(base,'laplace') || has(base,u)
        canShift=false;
        bSteps{end+1}='!This translated formula has no available table transform. Use the Integrate tab instead.'; %#ok<AGROW>
        break
    end
    parts(k)=exp(-s*d(k))*base;
    bSteps{end+1}=[tag '=' tex(parts(k))]; %#ok<AGROW>
end
Pstep=[]; verified=false;
if canShift
    Pstep=simplify(sum(parts));
    bSteps{end+1}=['P(s)=' signedSum(parts)];
    bSteps{end+1}=['P(s)=' tex(Pstep)];
    verified=zero(simplify(P-Pstep,'Steps',12));
end
common={'#Repeat the entire first cycle',...
    '\mathrm{Re}(s)>0,\qquad F(s)=P(s)(1+e^{-sT}+e^{-2sT}+\cdots)',...
    ['F(s)=\frac{P(s)}{1-e^{-sT}}=\frac{' tex(P) '}{1-' tex(exp(-T*s)) '}'],...
    ['F(s)=' tex(F)],'#Checks'};
if verified
    common{end+1}='!The integral and unit-step methods give the same one-cycle transform.';
else
    common{end+1}='!MATLAB could not confirm agreement of the two methods. Review the integral and its limits.';
end
match=[];
if hasCandidate
    discrepancy=simplify(candidate-F,'Steps',25);
    common{end+1}=['F_{\mathrm{yours}}(s)-F(s)=' tex(discrepancy)];
    if zero(discrepancy)
        match=true;
        common{end+1}='!Your expression agrees with the repeated transform.';
    elseif ~isAlways(discrepancy==0,'Unknown','true')
        match=false;
        common{end+1}='!The expressions differ. Compare the period, signs and integration limits.';
    else
        common{end+1}='!MATLAB could not decide whether these expressions agree.';
    end
end
steps=[aSteps bSteps common];
info=struct('T',T,'P',P,'F',F,'window',window,'edges',d,'inputs',f,...
    'Pstep',Pstep,'verified',verified,'match',match,'hasCandidate',hasCandidate);
read={'#What MATLAB read',[periodText ',\qquad f(t+T)=f(t),\quad t\geq 0']};
for k=1:n
    read{end+1}=['f(t)=' tex(f(k)) ',\qquad ' tex(d(k)) '\leq t < ' tex(d(k+1))]; %#ok<AGROW>
end
if hasCandidate
    read=[read {'#Your entry for comparison',['F(s)=' tex(candidate)]}];
end
info.preview=read;
info.integralSteps=[aSteps common];info.shiftSteps=[bSteps common];
end

function x=readExpr(raw,tag,allowed)
if isa(raw,'sym')
    if ~isscalar(raw),error('%s needs a single expression.',tag);end
    str=char(raw);
elseif isnumeric(raw) && isscalar(raw) && isreal(raw) && isfinite(raw)
    x=sym(raw,'r');return
elseif ischar(raw) || (isstring(raw)&&isscalar(raw))
    str=strtrim(char(raw));
else
    error('%s needs a finite number or a single expression.',tag)
end
if isempty(str)||~isempty(regexp(str,'[^a-zA-Z0-9 +\-\^*/().]','once'))
    error('%s needs a formula such as 0, T/2, 2*t or sin(w*t).',tag)
end
tokens=regexp(str,'[A-Za-z]+','match');
for k=1:numel(tokens)
    name=tokens{k};
    if any(strcmp(name,{'pi','sin','cos','exp','sinh','cosh','tanh','omega'})),continue;end
    if numel(name)~=1 || any(strcmp(name,{'i','j','e','u'})) || ...
            (any(strcmp(name,{'t','s'})) && ~strcmp(name,allowed))
        error('%s contains an unexpected name, %s. Use * for products and exp for exponentials.',tag,name)
    end
end
fn=regexp(str,'([A-Za-z]+)\s*\(','tokens');
for k=1:numel(fn)
    if ~any(strcmp(fn{k}{1},{'sin','cos','exp','sinh','cosh','tanh'}))
        error('%s needs * before a parenthesis, for example 2*(t-1).',tag)
    end
end
try
    x=str2sym(str);
catch
    error('Cannot parse %s. Use * for products, exp(-t) for exponentials and pi for the constant.',tag)
end
if ~isscalar(x) || ~isempty(regexp(char(x),'\<(Inf|NaN|undefined|infinity|zoo|i)\>','once'))
    error('%s must be a finite real expression.',tag)
end
if strcmp(allowed,'t')
    [~,bottom]=numden(x);
    if has(bottom,sym('t')) || contains(char(x),'tanh(')
        error('%s needs an ordinary polynomial, sine, cosine or exponential piece without poles.',tag)
    end
end
end

function ok=positive(q)
% Prove order for positive time parameters without changing assumptions.
if isempty(symvar(q))
    z=double(q);ok=isreal(z)&&isfinite(z)&&z>0;return
end
try
    [top,bot]=numden(q);
    a=double(coeffs(expand(top),symvar(q)));
    b=double(coeffs(expand(bot),symvar(q)));
    ok=~isempty(a)&&~isempty(b)&&isreal(a)&&isreal(b)&& ...
        ((all(a>0)&&all(b>0)) || (all(a<0)&&all(b<0)));
catch
    ok=isAlways(q>0,'Unknown','false');
end
end

function paint(p,lines,ink,accent)
showPanel(p,lines,ink,accent,false)
end

function showFormula(p,z,caption,ink,accent)
lines={z};
if ~isempty(caption),lines=[{['#' caption]} lines];end
showPanel(p,lines,ink,accent,true)
end

function showPanel(p,lines,ink,accent,pinned)
% Reflow the first page from the exact expressions used by the solver.
% Discard the old panel's measurements on every new solve.
if isempty(lines) || ~isvalid(p),return;end
p.AutoResizeChildren='off';p.SizeChangedFcn=[];
data=struct('ink',ink,'accent',accent,'pinned',pinned,'width',0,...
    'cache',containers.Map('KeyType','char','ValueType','double'));
data.lines=lines;p.UserData=data;
redrawPanel(p,true)
end

function redrawPanel(p,first)
if ~isvalid(p) || ~isstruct(p.UserData) || strcmp(p.Visible,'off'),return;end
if ~first && isempty(p.Children),return;end
data=p.UserData;
w=p.InnerPosition(3);
if abs(w-data.width)<2 && ~first,return;end
p.SizeChangedFcn=[];data.width=w;p.UserData=data;
delete(p.Children)
mathpaint(p,data.lines,14+double(data.pinned),data.ink,data.accent,data.cache,w,data.pinned)
if isvalid(p),p.SizeChangedFcn=@(src,~)redrawPanel(src,false);end
end

function mathpaint(parent,lines,fs,ink,accent,cache,areaWidth,pinned)
% Measure each rendered formula in a separate intrinsic-width column.
% A nested fraction therefore takes both its true height and true width.
% Widths are cached by font size and formula, never by the screen size.
lines=cellfun(@strtrim,lines(:).','UniformOutput',false);
margin=64;mathSize=fs+3;
width=max(110,areaWidth-margin);
id=0;
for pass=1:18
    widths=mathmeasure(parent,lines,mathSize,cache);
    big=find(widths>width);
    if isempty(big),break;end
    for j=fliplr(big(:).')
        z=lines{j};
        [pair,id]=mathbreak(z,id);
        if pass==18 || isempty(pair)
            % An indivisible, excessively long numeral or unsupported token.
            % Retain all characters and explicitly label the exact source.
            pair={'!Exact LaTeX for an indivisible expression',['!' z]};
        end
        lines=[lines(1:j-1) pair lines(j+1:end)];
    end
end
pad=[14 12 23 14];gap=10;
if pinned,pad=[12 7 20 7];gap=4;end
g=uigridlayout(parent,[numel(lines) 1],'ColumnWidth',{'1x'},...
    'RowHeight',repmat({'fit'},1,numel(lines)),'Padding',pad,...
    'BackgroundColor',parent.BackgroundColor,'Scrollable','on','RowSpacing',gap);
for j=1:numel(lines)
    z=lines{j};
    if startsWith(z,'#') || startsWith(z,'!')
        col=ink;weight='normal';sizeText=fs;
        if z(1)=='#',col=accent;weight='bold';sizeText=fs+1;end
        step=max(10,floor(width/(sizeText+1)));
        body=regexprep(z(2:end),['(\S{' num2str(step) '})(?=\S)'],['$1' newline]);
        uilabel(g,'Text',body,'FontSize',sizeText,'FontColor',col,'WordWrap','on',...
            'FontWeight',weight,'Interpreter','none');
    else
        uilabel(g,'Text',['$$' z '$$'],'FontSize',mathSize,'Interpreter','latex',...
            'FontColor',ink,'UserData',[cache([num2str(mathSize) '/' z]) width]);
    end
end
drawnow
if pinned && isvalid(g)
    % Keep a compact answer for short results. Reserve room for wrapped
    % continuations without displacing the problem and its working.
    need=sum(pad([2 4]))+gap*(numel(lines)-1)+10;
    for k=1:numel(lines)
        name=['height/' num2str(mathSize) '/' lines{k}];
        if isKey(cache,name),need=need+cache(name);else,need=need+26;end
    end
    fig=ancestor(parent,'figure');
    parent.Parent.RowHeight{parent.Layout.Row}=min(ceil(fig.Position(4)*.43),max(66,need));
end
end

function widths=mathmeasure(parent,lines,sz,cache)
prefix=[num2str(sz) '/'];
widths=zeros(size(lines));
ids=find(~startsWith(lines,'#') & ~startsWith(lines,'!'));
if isempty(ids),return;end
keys=strcat(prefix,lines(ids));
todo=unique(keys(~isKey(cache,keys)),'stable');
for first=1:36:numel(todo)
    group=todo(first:min(numel(todo),first+35));n=numel(group);
    probe=uipanel(parent,'Position',[1 1 4 4],'BorderType','none','BackgroundColor',parent.BackgroundColor);
    cleanup=onCleanup(@()delete(probe));
    grid=uigridlayout(probe,[1 n],'Padding',[0 0 0 0],'ColumnSpacing',0,...
        'ColumnWidth',repmat({'fit'},1,n),'RowHeight',{'fit'},'Scrollable','on',...
        'BackgroundColor',parent.BackgroundColor);
    labels=gobjects(1,n);
    for j=1:n
        labels(j)=uilabel(grid,'Text',['$$' group{j}(numel(prefix)+1:end) '$$'],...
            'FontSize',sz,'Interpreter','latex');
    end
    elapsed=tic;last=zeros(1,n);stable=0;
    while toc(elapsed)<4
        drawnow;pause(.035)
        if ~isvalid(parent),return;end
        pos=vertcat(labels.Position);w=pos(:,3).';
        if all(w>0) && ~all(w==31 & pos(:,4).'==22) && isequal(w,last)
            stable=stable+1;
            if stable>=2,break;end
        else
            stable=0;
        end
        last=w;
    end
    for j=1:n
        if w(j)>0 && ~(w(j)==31 && pos(j,4)==22)
            cache(group{j})=ceil(w(j));
            cache(['height/' group{j}])=ceil(pos(j,4));
        else
            cache(group{j})=numel(group{j})*sz;
        end
    end
    clear cleanup
end
for j=1:numel(ids),widths(ids(j))=cache(keys{j});end
end

function [pair,id]=mathbreak(z,id)
% Only break outside braces, exponents, function arguments and brackets.
% Inside a large fraction or grouped product define an auxiliary quantity
% instead of cutting through a denominator or stretching a delimiter.
pair={};idx=mathcuts(z);n=numel(z);
if ~isempty(idx)
    [~,i]=min(abs(idx-(n+1)/2));
    k=idx(i);
    a=strtrim(z(1:k-1));b=strtrim(z(k:end));
    if startsWith(b,',')
        a=[a ','];b=strtrim(regexprep(b,'^,\s*(\\q?quad)?',''));
    end
    if ~isempty(a) && ~isempty(b),pair={a,b};return;end
end
% Find matched groups, including the braces within a \frac. Extract only
% complete expressions with a legal inner line break.
stack=[];best=[];amount=0;
for k=1:n
    if k>1 && z(k-1)=='\',continue;end
    if ismember(z(k),'([{')
        stack(end+1)=k; %#ok<AGROW>
    elseif ismember(z(k),')]}') && ~isempty(stack)
        a=stack(end);stack(end)=[];b=k-1;
        if b>=6 && strcmp(z(b-5:b),'\right'),b=b-6;end
        if b-a>max(9,amount) && ~isempty(mathcuts(z(a+1:b)))
            amount=b-a;best=[a b];
        end
    end
end
if ~isempty(best)
    id=id+1;name=['B_{' num2str(id) '}'];a=best(1);b=best(2);
    if ~isempty(regexp(z(a+1:b),'(?<![a-z\\])t(?![a-z])','once'))
        name=[name '(t)'];
    elseif ~isempty(regexp(z(a+1:b),'(?<![a-z\\])s(?![a-z])','once'))
        name=[name '(s)'];
    end
    pair={[z(1:a) name z(b+1:end)],[name '=' z(a+1:b)]};
end
end

function idx=mathcuts(z)
idx=[];depth=0;
for k=1:numel(z)
    c=z(k);
    if ismember(c,'([{')
        depth=depth+1;
    elseif ismember(c,')]}')
        depth=max(0,depth-1);
    elseif depth==0 && k>1 && k<numel(z)
        if ismember(c,'+-=,') && ~ismember(z(k-1),'^_=\')
            if ~isempty(strtrim(z(1:k-1))) && ~isempty(strtrim(z(k+1:end)))
                idx(end+1)=k; %#ok<AGROW>
            end
        elseif c=='\' && startsWith(z(k:end),'\longleftrightarrow')
            idx(end+1)=k; %#ok<AGROW>
        end
    end
end
if ~isempty(idx)
    useful=idx(idx>3 & idx<numel(z)-2);
    if ~isempty(useful),idx=useful;end
end
end

function str = signedSum(v)
str=tex(v(1));
for j=2:numel(v)
    q=tex(v(j));
    if startsWith(q,'-'),str=[str ' - ' q(2:end)];else,str=[str ' + ' q];end %#ok<AGROW>
end
end

function z = tex(x)
z=latex(x);
z=strrep(z,'\mathrm{heaviside}','H');
z=strrep(z,'\operatorname{heaviside}','H');
z=strrep(z,'heaviside','H');
z=strrep(z,'\mathrm{e}','e');
z=strrep(z,'\mathrm{i}','i');
end

function tf = zero(x)
tf = isequal(x,sym(0)) || isAlways(x == 0,'Unknown','false');
end


