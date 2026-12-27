function [x,steps,info] = lt2ode(eq,initial,pieces)
%LT2ODE   Laplace solution of a first- or second-order initial-value problem.
%   Press Run for the solver. Choose Example 10 or Example 11 or edit the
%   equation, initial values and the start time and formula of each piece.
%   Each new row replaces the previous piece. The last continues forever.
%   The equation has real constant coefficients and the input is ordinary,
%   piecewise continuous, with rational transforms of its translated pieces.
%   Requires MATLAB with Symbolic Math Toolbox. No additional files needed.
%
%   From a script, with numeric, text or symbolic constants:
%     [x,steps,info] = lt2ode("x' + x = f(t)",0,{0,'t';1,0});
%     [x,steps,info] = lt2ode("x'' + 5x' + 6x = f(t)",[0,2],{0,3;6,0});
%   x is valid for t>=0. info.branches lists interval expressions.
%   info.X, info.F and info.verified contain the transforms and checks.
%   Steps use TeX. Prefixes # and ! denote headings and ordinary text.
%   Reference: LT2 pp.45-58 and the course formula table pp.1,3-6.
if nargin==0 && nargout==0
    openODE()
    return
end
if nargin~=3
    error('Run lt2ode on its own or supply an equation, initial values and two-column input pieces.')
end
[x,steps,info]=solveODE(eq,initial,pieces,[]);
end

function openODE()
ink=[.065 .15 .23]; muted=[.28 .36 .43]; teal=[.015 .38 .355];
white=[1 1 1]; pale=[.902 .965 .945]; gray=[.945 .96 .975]; red=[.70 .19 .09];
win=uifigure('Name','LT2   |   Differential equations','Tag','SDU_LT2_ODE',...
    'Color',white,'Position',[70 65 1140 650],'Visible','off');
movegui(win,'center')
outer=uigridlayout(win,[1 2],'Padding',[0 0 0 0],'ColumnSpacing',0, ...
    'ColumnWidth',{322,'1x'},'BackgroundColor',white);
form=uigridlayout(outer,[13 2],'ColumnWidth',{'1x','1x'},...
    'RowHeight',{27,33,21,36,21,34,25,34,19,'1x',29,28,42},...
    'RowSpacing',6,'ColumnSpacing',10,'Padding',[17 14 17 16],...
    'BackgroundColor',gray);
at(label(form,'LT2    /    Differential equations',17,ink,true),1,[1 2])
at(button(form,'Example 10',@(~,~)preset(10),white,teal),2,1)
at(button(form,'Example 11',@(~,~)preset(11),white,teal),2,2)
at(label(form,'Equation',13,ink,true),3,[1 2])
eqField=box(form,''); at(eqField,4,[1 2])
eqField.Tooltip='Example: 2*x'''' + 3*x'' + x = f(t). Use real, constant coefficients.';
at(label(form,'x(0)',14,ink,true),5,1)
at(label(form,'x''(0)   (2nd order)',13,ink,true),5,2)
xField=box(form,''); at(xField,6,1)
vField=box(form,''); at(vField,6,2)
at(label(form,'Piecewise input   f(t)',14,ink,true),7,[1 2])
note=label(form,'Start at 0. Each formula runs until the next start. The last row continues indefinitely.',12,muted,false);
note.WordWrap='on'; at(note,8,[1 2])
at(label(form,'Start time          Formula in t',12,muted,true),9,[1 2])
rows=uigridlayout(form,[1 2],'RowHeight',{34},'ColumnWidth',{78,'1x'},...
    'Padding',[0 0 12 0],'RowSpacing',5,'ColumnSpacing',10, ...
    'Scrollable','on','BackgroundColor',gray);
at(rows,10,[1 2])
at(button(form,'+ Add row',@addRow,white,teal),11,1)
at(button(form,'Remove last',@removeRow,white,muted),11,2)
at(label(form,'Use t^2, 2*t, sin(t), exp(-t) or pi.',12,muted,false),12,[1 2])
go=button(form,'Solve',@doSolve,teal,white);go.FontSize=16;
at(go,13,[1 2])
out=uigridlayout(outer,[4 3],'RowHeight',{26,96,32,'1x'}, ...
    'ColumnWidth',{'1x','1x','1x'},'Padding',[17 14 17 12], ...
    'ColumnSpacing',8,'RowSpacing',8,'BackgroundColor',white);
at(label(out,['Solution for t ' char(8805) ' 0'],17,ink,true),1,[1 2])
state=label(out,'',13,teal,true);state.HorizontalAlignment='right';at(state,1,3)
answer=uipanel(out,'BackgroundColor',pale,'BorderType','none', ...
    'Scrollable','off');
at(answer,2,[1 3])
tabs=cell(1,3); pages=cell(1,3);
titles={'Working','Intervals & checks','Graphs'};
for i=1:3
    tabs{i}=button(out,titles{i},@(~,~)selectPage(i),gray,muted); at(tabs{i},3,i)
    pages{i}=uipanel(out,'BackgroundColor',white,'BorderType','none','Visible','off');
    at(pages{i},4,[1 3])
end
rowBoxes=cell(0,2); results=[]; busy=false; loading=false;
win.Visible='on';
drawnow
preset(10)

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
        if example==10
            eqField.Value='x'' + x = f(t)';xField.Value='0';vField.Value='';
            data={'0','t';'1','0'};
        else
            eqField.Value='x'''' + 5x'' + 6x = f(t)';xField.Value='0';vField.Value='2';
            data={'0','3';'6','0'};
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
                plotResponse(pages{3},results,teal,ink)
            catch
                delete(pages{3}.Children);
                uilabel(pages{3},'Position',[10 10 580 60],'Text','Graph unavailable for this input. See Intervals & checks.','FontColor',muted);
            end
        end
    end
    function showText(msg,color)
        delete(answer.Children)
        paint(answer,{['!' msg]},color,color)
    end
    function showAnswer(expr)
        if ~isvalid(win),return;end
        delete(answer.Children)
        showFormula(answer,['x(t) = ' tex(expr)],'ANSWER',ink,teal)
        state.Text='Checking solution';drawnow
    end
    function doSolve(~,~)
        if busy,return;end
        busy=true; results=[];
        go.Enable='off';go.Text='Solving';state.Text='Calculating';state.FontColor=teal;
        for ii=1:3,delete(pages{ii}.Children);end
        selectPage(1)
        showText('Transforming the input and equation...',muted)
        drawnow
        try
            data=cellfun(@(h)h.Value,rowBoxes,'UniformOutput',false);
            [~,list,result]=solveODE(eqField.Value,{xField.Value,vField.Value},data,@showAnswer);
            if ~isvalid(win),return;end
            results=result;
            detail=[{'#Input on each interval'} intervalLines('f',result.inputs,result.starts) ...
                {'#Response on each interval'} intervalLines('x',result.branches,result.starts) result.checks];
            results.secondPage=detail;
            paint(pages{1},[result.preview list(:).'],ink,teal)
            if result.verified
                state.Text='Verified';
            else
                state.Text='Review checks';state.FontColor=red;
            end
        catch err
            if ~isvalid(win),return;end
            state.Text='Check input';state.FontColor=red;
            showText(err.message,red)
            paint(pages{1},{'#How to enter the problem'; ...
                '!Use a first- or second-order linear equation with constant coefficients, for example x'''' + 5x'' + 6x = f(t).'; ...
                '!Enter x(0). For second order, also enter x''(0).';...
                '!Use one row per interval, starting at time zero. Add a final zero row if the input switches off.'},ink,teal)
        end
        if isvalid(win)
            go.Text='Solve';go.Enable='on';busy=false;
        end
    end
end

function plotResponse(parent,info,teal,ink)
g=uigridlayout(parent,[2 1],'Padding',[4 2 4 2],'RowSpacing',8,'BackgroundColor',[1 1 1]);
d=double(info.starts);
right=max([5,d(end)*1.5,d(end)+3]); t=sym('t');
colors={[.77 .32 .10],teal};
names={'Input  f(t)','Response  x(t)'};
for r=1:2
    ax=uiaxes(g,'Color',[1 1 1],'XColor',ink,'YColor',ink,'GridColor',ink,'GridAlpha',.12);
    ax.Toolbar.Visible='off';hold(ax,'on');grid(ax,'on');
    if r==1,branches=info.inputs;else,branches=info.branches;end
    for k=1:numel(d)
        if k<numel(d),stop=d(k+1);else,stop=right;end
        times=linspace(d(k),stop,420);
        fn=matlabFunction(branches(k),'Vars',t);
        v=double(fn(times))+zeros(size(times));
        plot(ax,times,v,'Color',colors{r},'LineWidth',1.8);
        if k>1
            xline(ax,d(k),'--','Color',[.49 .56 .64],'LineWidth',.8);
        end
        if r==1 && k<numel(d)
            plot(ax,times(end),v(end),'o','MarkerSize',5,'Color',colors{r},'MarkerFaceColor','white')
        end
        if r==1
            plot(ax,times(1),v(1),'o','MarkerSize',5,'Color',colors{r},'MarkerFaceColor',colors{r})
        end
    end
    title(ax,names{r},'FontSize',13,'Color',ink)
    xlim(ax,[0 right])
    if r==2,xlabel(ax,'Time  t','Color',ink);end
end
end

function [x,steps,info] = solveODE(eq,initial,pieces,preview)
[a,b,c,x0,v0,d,f]=parseLt2(eq,initial,pieces);
s=sym('s'); t=sym('t'); u=sym('u');
order=1+double(~zero(a)); n=numel(d);
P=a*s^2+b*s+c; I=a*(s*x0+v0)+b*x0;
delta=sym(zeros(1,n));
local=sym(zeros(1,n)); Fpart=local; R=local; base=local;
force=sym(0); X=sym(0); x=sym(0);
for k=1:n
    if k==1, delta(k)=f(k); else, delta(k)=simplify(f(k)-f(k-1)); end
    local(k)=simplify(expand(subs(delta(k),t,u+d(k))));
    Fpart(k)=simplifyFraction(laplace(local(k),u,s));
    if hasSymType(Fpart(k),'laplace') || has(Fpart(k),u)
        error('The formula in row %d has no supported table transform.',k)
    end
    N=Fpart(k);
    if k==1, N=N+I; end
    R(k)=simplifyFraction(N/P);
    if ~zero(R(k))
        [rn,rd]=numden(R(k));
        try
            degN=polynomialDegree(rn,s); degD=polynomialDegree(rd,s);
        catch
            error('Use input pieces with rational Laplace transforms, such as t, sin(t) or exp(-t).')
        end
        if ~isfinite(degN) || ~isfinite(degD) || degN>=degD
            error('Unsupported transform in row %d. Use an ordinary continuous formula for that interval.',k)
        end
        base(k)=ilaplace(R(k),s,t);
        if hasSymType(base(k),'ilaplace') || hasSymType(base(k),'dirac')
            error('The ordinary inverse transform for row %d could not be calculated.',k)
        end
    end
    E=exp(-d(k)*s);
    force=force+E*Fpart(k);
    X=X+E*R(k);
    if k==1
        x=base(k);
    else
        x=x+heaviside(t-d(k))*subs(base(k),t,t-d(k));
    end
end
if ~isempty(preview), preview(x); end
% Build the time-domain branches without substituting a value for H(0).
branches=sym(zeros(1,n));
for k=1:n
    branch=subs(base(k),t,t-d(k));
    if k>1, branch=branches(k-1)+branch; end
    branches(k)=simplify(branch);
end
info=struct('verified',false,'branches',branches,'starts',d,'inputs',f, ...
    'F',force,'X',X,'order',order,'solution',x);
info.lhsTex=strtrim(linearLine(a,b,c,0,x0,v0));
info.icTex=valuesLine(order,x0,v0);
read={'#What MATLAB read',[info.lhsTex ' = f(t)'],info.icTex};
info.preview=[read intervalLines('f',f,d)];
steps={'#1   Write the input using Heaviside steps'};
steps{end+1}=['f(t) = ' switchSum(delta,d,t,true)];
if n>1
    for k=2:n
        if zero(delta(k)),continue;end
        D=tex(d(k)); idx=num2str(k-1);
        steps{end+1}=['\Delta_{' idx '}(t) = ' wrap(f(k)) ' - ' wrap(f(k-1)) ...
            ' = ' tex(delta(k))]; %#ok<AGROW>
        if has(delta(k),t)
            steps{end+1}=['u = ' tex(t-d(k)) ',\qquad \Delta_{' idx '}(u+' D ') = ' tex(local(k))]; %#ok<AGROW>
        end
    end
end
steps{end+1}='#2   Transform the input';
if n>1
    steps{end+1}='\mathcal{L}\{H(t-d)q(t)\} = e^{-ds}\mathcal{L}_u\{q(u+d)\}';
end
for k=1:n
    if zero(delta(k)), continue; end
    atom=switchSum(delta(k),d(k),t,true);
    mid='';
    if k>1
        mid=[tex(exp(-d(k)*s)) '\,\mathcal{L}_u\{' tex(local(k)) '\} = '];
    end
    steps{end+1}=['\mathcal{L}\{' atom '\} = ' mid tex(exp(-d(k)*s)*Fpart(k))]; %#ok<AGROW>
end
steps{end+1}=['F(s) = ' delaySum(Fpart,d,s)];
steps{end+1}='#3   Transform the equation and insert the initial values';
steps{end+1}=[linearLine(a,b,c,0,x0,v0) ' = f(t),\qquad ' valuesLine(order,x0,v0)];
steps{end+1}=[linearLine(a,b,c,1,x0,v0) ' = F(s)'];
if ~zero(x0) || ~zero(v0)
    steps{end+1}=[linearLine(a,b,c,2,x0,v0) ' = F(s)'];
end
steps{end+1}=[wrap(P) 'X(s) = F(s)' plusTerm(I)];
steps{end+1}='#4   Isolate X(s) and separate delays';
steps{end+1}=['X(s) = \frac{F(s)' plusTerm(I) '}{' tex(P) '}'];
steps{end+1}=['X(s) = ' delaySum(R,d,s)];
if n>1
    parts='';
    for k=1:n
        if zero(R(k)),continue;end
        if ~isempty(parts), parts=[parts ' + ']; end %#ok<AGROW>
        if k>1, parts=[parts tex(exp(-d(k)*s)) '\,']; end %#ok<AGROW>
        parts=[parts 'R_{' num2str(k-1) '}(s)']; %#ok<AGROW>
    end
    if isempty(parts),parts='0';end
    steps{end+1}=['X(s) = ' parts];
end
% Match the partial fractions to the table and independently compare inverses.
count=4; inversionOK=true;
for k=1:n
    if zero(R(k)), continue; end
    if n==1, G='X(s)'; g='x(t)'; else
        G=['R_{' num2str(k-1) '}(s)']; g=['r_{' num2str(k-1) '}(t)'];
    end
    count=count+1;
    if k==1, suffix='Undelayed part'; else, suffix=['Part delayed by ' char(d(k))]; end
    [num,den]=numden(R(k));
    Pfrac=partfrac(R(k),s);
    [rows,normalized]=tableRows(Pfrac,s);
    pre={};
    if numel(rows)>1,pre=setup(num,den,s);end
    if ~zero(simplifyFraction(sum(rows)-R(k)))
        error('The partial fractions could not be verified for input row %d.',k)
    end
    if ~isempty(pre)
        steps{end+1}=['#' num2str(count) '   ' suffix '   /   Partial fractions']; %#ok<AGROW>
        steps{end+1}=[G ' = ' tex(R(k)) ' = ' pre{1}]; %#ok<AGROW>
        for h=2:numel(pre), steps{end+1}=pre{h}; end %#ok<AGROW>
        steps{end+1}=[G ' = ' signedSum(rows)]; %#ok<AGROW>
    else
        steps{end+1}=['#' num2str(count) '   ' suffix '   /   Inverse transform']; %#ok<AGROW>
        line=[G ' = ' tex(R(k))];
        if numel(rows)>1 || ~isequal(R(k),rows(1)),line=[line ' = ' signedSum(rows)];end %#ok<AGROW>
        steps{end+1}=line; %#ok<AGROW>
    end
    accumulated=sym(0);
    for j=1:numel(rows)
        v=ilaplace(rows(j),s,t);
        if hasSymType(v,'ilaplace'),error('One table entry could not be inverted.');end
        lhs=tex(rows(j));
        if ~isempty(normalized{j}),lhs=[lhs ' = ' normalized{j}];end %#ok<AGROW>
        steps{end+1}=[lhs ' \quad\longleftrightarrow\quad ' tex(v)]; %#ok<AGROW>
        accumulated=accumulated+v;
    end
    inversionOK=inversionOK && same(accumulated,base(k));
    steps{end+1}=[g ' = ' tex(base(k))]; %#ok<AGROW>
end
if n>1
    count=count+1;
    steps{end+1}=['#' num2str(count) '   Apply the second shift theorem'];
    parts='';
    for k=1:n
        if zero(R(k)), continue; end
        if ~isempty(parts),parts=[parts ' + '];end %#ok<AGROW>
        arg=tex(t-d(k));
        if k>1,parts=[parts 'H\left(' arg '\right)\,'];end %#ok<AGROW>
        parts=[parts 'r_{' num2str(k-1) '}\left(' arg '\right)']; %#ok<AGROW>
    end
    if isempty(parts),parts='0';end
    steps{end+1}=['x(t) = ' parts];
    shifted=switchSum(base,d,t,false);
    steps{end+1}=['x(t) = ' shifted];
    if ~strcmp(shifted,tex(x)), steps{end+1}=['x(t) = ' tex(x)];end
elseif zero(x)
    steps{end+1}='x(t) = 0';
end
steps{end+1}=['#' num2str(count+1) '   Read off the solution on each interval'];
steps=[steps intervalLines('x',branches,d)];
% Verify smooth interval equations and matching states at every switch.
[ok,checks]=checkODE(a,b,c,x0,v0,f,branches,d,t,order,inversionOK);
info.verified=ok;
info.checks=checks;
steps=[steps checks];
end

function [ok,notes]=checkODE(a,b,c,x0,v0,f,x,d,t,order,inverseOK)
ok=inverseOK;
notes={'#Check   /   Initial values, intervals and switches'};
notes{end+1}='!The residual is the left side minus the input, inside each interval. At each switch, check the change in x and, for second order, its first derivative.';
if ~inverseOK
    notes{end+1}='!The termwise inverse could not be matched to the direct inverse.';
end
xp=diff(x(1),t);
actual0=simplify(subs(x(1),t,0));
actualV=simplify(subs(xp,t,0));
ok=ok && same(actual0,x0);
if order==2, ok=ok && same(actualV,v0);end
notes{end+1}=valuesLine(order,actual0,actualV);
for k=1:numel(x)
    idx=num2str(k-1);
    residual=simplify(a*diff(x(k),t,2)+b*diff(x(k),t)+c*x(k)-f(k));
    ok=ok && zero(residual);
    inner=strrep(strrep(bounds(d,k),'\leq','<'),'\geq','>');
    notes{end+1}=['\mathcal{R}_{' idx '}(t) = ' tex(residual) ',\qquad ' inner]; %#ok<AGROW>
    if k==1,continue;end
    jump=simplify(subs(x(k)-x(k-1),t,d(k)));
    ok=ok && zero(jump);
    line=['t=' tex(d(k)) ',\quad x(t^+)-x(t^-) = ' tex(jump)];
    if order==2
        dv=simplify(subs(diff(x(k)-x(k-1),t),t,d(k)));
        ok=ok && zero(dv);
        line=[line ',\quad x^\prime(t^+)-x^\prime(t^-) = ' tex(dv)]; %#ok<AGROW>
    end
    notes{end+1}=line; %#ok<AGROW>
end
if ok
    notes{end+1}='!Verified. The initial data match, each interval satisfies the equation and the required states are continuous.';
else
    notes{end+1}='!Review the checks. MATLAB could not verify every identity.';
end
end

function q=intervalLines(tag,values,d)
q=cell(1,numel(d));
for k=1:numel(d)
    q{k}=[tag '(t) = ' tex(values(k)) ',\qquad ' bounds(d,k)];
end
end

function z=bounds(d,k)
if k<numel(d)
    z=[tex(d(k)) '\leq t < ' tex(d(k+1))];
else
    z=['t\geq ' tex(d(k))];
end
end

function z=valuesLine(order,x,v)
z=['x(0) = ' tex(x)];
if order==2,z=[z ',\quad x^\prime(0) = ' tex(v)];end
end

function z=linearLine(a,b,c,mode,x0,v0)
switch mode
    case 0
        names={'x^{\prime\prime}(t)','x^\prime(t)','x(t)'};
    case 1
        names={'\left[s^2X(s)-s x(0)-x^\prime(0)\right]', ...
            '\left[s X(s)-x(0)\right]','X(s)'};
    case 2
        names={['\left[s^2X(s)' plusTerm(-sym('s')*x0) plusTerm(-v0) '\right]'], ...
            ['\left[s X(s)' plusTerm(-x0) '\right]'],'X(s)'};
end
coefs=[a,b,c]; z='';
for j=1:3
    if zero(coefs(j)), continue; end
    v=coefs(j);
    if isAlways(v<0,'Unknown','false')
        z=[z ' - ']; v=-v; %#ok<AGROW>
    elseif ~isempty(z), z=[z ' + ']; %#ok<AGROW>
    end
    if ~zero(v-1),z=[z wrap(v) '\,'];end %#ok<AGROW>
    z=[z names{j}]; %#ok<AGROW>
end
end

function z=plusTerm(q)
if zero(q), z=''; return;end
z=tex(q);
if startsWith(z,'-'),z=[' - ' z(2:end)];else,z=[' + ' z];end
end

function z=wrap(x)
z=tex(x);
if isSymType(x,'plus') || startsWith(z,'-'), z=['\left(' z '\right)'];end
end

function out=delaySum(vals,d,s)
terms=vals;
for k=1:numel(vals), terms(k)=exp(-d(k)*s)*vals(k);end
terms=terms(~arrayfun(@(k)zero(terms(k)),1:numel(terms)));
if isempty(terms),out='0';else,out=signedSum(terms);end
end

function out=switchSum(vals,d,t,forcing)
% Use grouped terms to show the substitution before simplifying.
out=''; marker=sym('LTshiftarg');
for k=1:numel(vals)
    v=vals(k); if zero(v), continue;end
    arg=tex(t-d(k));
    if ~forcing && ~zero(d(k))
        content=tex(subs(v,t,marker));
        content=strrep(content,['\left(' tex(marker) '\right)'],['\left(' arg '\right)']);
        content=strrep(content,tex(marker),['\left(' arg '\right)']);
        term=['H\left(' arg '\right)\left[' content '\right]'];
    elseif forcing
        H=['H\left(' arg '\right)'];
        prefix='';
        if ~isSymType(v,'plus') && startsWith(tex(v),'-'),prefix='-';v=-v;end
        if zero(v-1),term=[prefix H];else,term=[prefix wrap(v) '\,' H];end
    else
        term=tex(v);
    end
    if ~isempty(out)
        if startsWith(term,'-'),out=[out ' - '];term=term(2:end);else,out=[out ' + '];end %#ok<AGROW>
    end
    out=[out term]; %#ok<AGROW>
end
if isempty(out),out='0';end
end


function [a,b,c,x0,v0,starts,inputs] = parseLt2(eq,initial,pieces)
% Read a linear left side, values at t=0 and successive time-domain pieces.
if isnumeric(eq) || isa(eq,'sym')
    if numel(eq)~=3, error('Enter three coefficients [a b c].'); end
    abc = reshape(sym(eq),1,3);
else
    raw = lt2clean(eq);
    sides = regexp(raw,'=','split');
    if numel(sides)>2 || (numel(sides)==2 && ~any(strcmp(sides{2},{'f','f(t)'})))
        error('Use f(t) on the right. Enter the actual formulas in the piecewise input.')
    end
    left = sides{1};
    if contains(left,'x') && contains(left,'y')
        error('Use one unknown throughout the equation, either x or y.')
    end
    left = regexprep(left,"([xy]'*)\(t\)",'$1');
    left = regexprep(left,"[xy]''",'W');
    left = regexprep(left,"[xy]'",'V');
    left = regexprep(left,'[xy]','Z');
    if contains(left,char(39)), error('Only first and second derivatives are supported.'); end
    p = lt2expr(left,'equation',{'W','V','Z','pi','sqrt'});
    vars = [sym('W'),sym('V'),sym('Z')];
    abc = [diff(p,vars(1)),diff(p,vars(2)),diff(p,vars(3))];
    if ~isempty(symvar(abc)) || ~isAlways(simplify(p-abc*vars.')==0,'Unknown','false')
        error('Use a linear equation with constant coefficients. Put all forcing terms in f(t).')
    end
    if contains(left,'W') && isAlways(abc(1)==0,'Unknown','false')
        error('The second derivative cancels. Remove it for a first-order equation.')
    end
end
if ~isempty(symvar(abc)) || ~isreal(double(abc)) || ~all(isfinite(double(abc)))
    error('The equation needs finite, real, numerical coefficients.')
end
a=abc(1); b=abc(2); c=abc(3);
first=isAlways(a==0,'Unknown','false');
if first && isAlways(b==0,'Unknown','false')
    error('Include a nonzero first or second derivative.')
end
if ischar(initial), initial={initial}; end
if ~iscell(initial), initial=num2cell(initial); end
if isempty(initial) || numel(initial)>2, error('Enter x(0) and, for second order, x''(0).'); end
x0=lt2constant(initial{1},'x(0)');
v0=sym(0);
if numel(initial)==2 && ~lt2blank(initial{2})
    v0=lt2constant(initial{2},'x''(0)');
    if first && ~isAlways(v0==0,'Unknown','false')
        error('A first-order equation only needs x(0). Leave x''(0) empty.')
    end
elseif ~first
    error('Enter x''(0) for the second-order equation.')
end
if ~iscell(pieces), pieces=num2cell(pieces); end
if size(pieces,2)~=2, error('Each piece needs a start time and a formula in t.'); end
starts=sym(zeros(1,0)); inputs=starts;
for k=1:size(pieces,1)
    if lt2blank(pieces{k,1}) && lt2blank(pieces{k,2}), continue; end
    d=lt2constant(pieces{k,1},sprintf('start time in row %d',k));
    if isempty(starts)
        if ~isAlways(d==0,'Unknown','false'), error('Start at t = 0. Use a zero first piece if needed.'); end
    elseif ~isAlways(d>starts(end),'Unknown','false')
        error('Start times must increase strictly. Check row %d.',k)
    end
    f=lt2expr(pieces{k,2},sprintf('formula in row %d',k), ...
        {'t','pi','sqrt','sin','cos','sinh','cosh','exp'});
    v=symvar(f);
    if ~isempty(v) && ~isequal(v,sym('t'))
        error('Only t may vary in row %d. Replace any other letters with numbers.',k)
    end
    if isempty(v) && (~isreal(double(f)) || ~isfinite(double(f)))
        error('The value in row %d must be finite and real.',k)
    end
    starts(end+1)=d; inputs(end+1)=f; %#ok<AGROW>
end
if isempty(starts), error('Add a first piece starting at 0. Use 0 for zero forcing.'); end
end

function out=lt2constant(v,name)
out=lt2expr(v,name,{'sqrt','pi','sin','cos','exp'});
if ~isempty(symvar(out)) || ~isreal(double(out)) || ~isfinite(double(out))
    error('Enter a finite real number for %s.',name)
end
end

function out=lt2expr(v,name,words)
if lt2blank(v), error('Enter the %s.',name); end
if isnumeric(v) || isa(v,'sym')
    out=sym(v);
else
    if strcmp(name,'equation'), z=char(v); else, z=lt2clean(v); end
    if ~isempty(regexp(z,'[^a-zA-Z0-9.+*/^()-]','once')) || ...
            ~all(ismember(regexp(z,'[a-zA-Z]+','match'),words))
        error('Check the %s. Use numbers, * for products and ^ for powers.',name)
    end
    % Insert explicit products after numbers and closing parentheses.
    % Work backwards so that earlier positions stay unchanged.
    for j=numel(z):-1:2
        isNumberEnd=ismember(z(j-1),'0123456789)');
        isVariable=ismember(z(j-1),'tWVZ') && (j==2 || ~isletter(z(j-2)));
        if (isNumberEnd && (isletter(z(j)) || z(j)=='(')) || (isVariable && z(j)=='(')
            z=[z(1:j-1) '*' z(j:end)];
        end
    end
    try
        out=str2sym(z);
    catch
        error('Check the parentheses and multiplication signs in the %s.',name)
    end
end
if ~isscalar(out), error('Use a single expression for the %s.',name); end
end

function z=lt2clean(v)
z=regexprep(lower(char(v)),'\s+','');
z=strrep(strrep(z,char(8722),'-'),char(960),'pi');
z=strrep(strrep(z,char(8217),char(39)),char(8242),char(39));
z=strrep(z,char(8243),[char(39) char(39)]);
z=regexprep(z,'\.([*/^])','$1');
end

function b=lt2blank(v)
b=isempty(v) || ((ischar(v) || isstring(v)) && isempty(strtrim(char(v))));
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

function tf = same(x,y)
tf=isequal(x,y) || zero(simplify(x-y));
end


function lines = setup(N,D,s)
lines = {};
% Write the same partial-fraction template one would use by hand.
factors = factor(D,s);
factors = factors(has(factors,s));
if numel(factors) < 2, return; end
letters = 'ABCDEFGHJKLMNPQRSTUVWXYZ';
if polynomialDegree(D,s) > numel(letters), return; end
U = sym([]); template = sym(0); cleared = sym(0);
for j = 1:numel(factors)
    q = factors(j);
    power = 1;
    for h = 1:j-1
        if isequal(q,factors(h)), power = power+1; end
    end
    top = sym(0);
    for r = polynomialDegree(q,s)-1:-1:0
        a = sym(letters(numel(U)+1));
        if has(N,a) || has(D,a), return; end
        U(end+1) = a; %#ok<AGROW>
        top = top+a*s^r;
    end
    template = template + top/q^power;
    cleared = cleared + top*simplifyFraction(D/q^power);
end
lines={tex(template)};
eq = coeffs(expand(cleared-N),s,'All');
if numel(eq) ~= numel(U), return; end
[M,b] = equationsToMatrix(eq(:),U);
v = linsolve(M,b);
if ~zero(simplifyFraction(subs(template,U,v(:).')-N/D))
    error('The symbolic coefficients could not be verified.')
end
lines{end+1}=[tex(N) ' = ' tex(collect(expand(cleared),s))];
vals=cell(1,numel(U));
for k=1:numel(U), vals{k}=[tex(U(k)) ' = ' tex(v(k))]; end
line=vals{1};
for k=2:numel(vals), line=[line ',\qquad ' vals{k}]; end %#ok<AGROW>
lines{end+1}=line;
end

function [rows,normalized] = tableRows(P,s)
% Split over a completed square into the table numerators s+h and w.
terms=summands(P);
rows=sym([]); normalized={};
for j=1:numel(terms)
    [N,D]=numden(terms{j});
    if polynomialDegree(D,s) == 2
        a = diff(D,s,2)/2;
        h = simplify(subs(diff(D,s),s,0)/(2*a));
        w2 = simplify(subs(D,s,-h)/a);
        if isAlways(w2 > 0,'Unknown','false')
            w = sqrt(w2);
            den = (s+h)^2+w2;
            gain = [simplify(diff(N,s)/a), simplify(subs(N,s,-h)/(a*w))];
            pairs = [(s+h)/den, w/den];
            for r=1:2
                if zero(gain(r)), continue; end
                rows(end+1)=gain(r)*pairs(r); %#ok<AGROW>
                normalized{end+1}=''; %#ok<AGROW>
                if r==2 && ~zero(w-1) && ~zero(gain(r)-1) && ~zero(gain(r)+1)
                    normalized{end}=['\left(' tex(gain(r)) '\right)\,' tex(pairs(r))];
                end
            end
            continue
        end
    end
    rows(end+1)=terms{j}; %#ok<AGROW>
    normalized{end+1}=''; %#ok<AGROW>
end
end

function pieces = summands(x)
if isSymType(x,'plus'), pieces = children(x); else, pieces = {x}; end
end

function tf = zero(x)
tf = isequal(x,sym(0)) || isAlways(x == 0,'Unknown','false');
end
