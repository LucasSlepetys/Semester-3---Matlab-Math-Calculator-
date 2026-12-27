function [y,steps] = inverseLT(F)
%INVERSELT  Automatic inverse Laplace transform with handwritten-style steps.
%   Press Run. Enter a transform using s and click Solve. The first input
%   is LT2 Example 9. Use * for multiplication and exp(-d*s) for a delay.
%   inverseLT(F)             Show the same page for a symbolic F or text.
%   [y,steps] = inverseLT(F) Return the answer and LaTeX lines without a UI.
%
%   Requires MATLAB with Symbolic Math Toolbox. No web service is used.
%   The working covers sums of strictly proper rational transforms with
%   optional nonnegative time delays. Use syms d positive when supplying
%   a symbolic delay through the command line. The one-sided inverse is
%   understood for t >= 0. LT2 takes H(0)=1, MATLAB defaults to 1/2.
%   Course references: LT2 pp.12-14,31 and the formula table pp.3-6.
if nargin < 1
    F = 'exp(-pi*s)*(s+3)/(s*(s^2+1))';
end
if nargout == 0
    openPage(F)
else
    [y,steps] = compute(F,[]);
end
end

function openPage(F)
navy = [0.08 0.17 0.25]; teal = [0.01 0.39 0.36];
paper = [1 1 1]; pale = [0.91 0.97 0.95];
if isa(F,'symfun'), F = formula(F); end
if isnumeric(F), F = sym(F); end
start = char(F);
win = uifigure('Name','LT2   |   Inverse Laplace','Color',paper, ...
    'Position',[90 70 920 650],'Visible','off','Tag','SDU_inverseLT_view');
movegui(win,'center')
grid = uigridlayout(win,[4 3],'BackgroundColor',paper, ...
    'RowHeight',{25,38,86,'1x'},'ColumnWidth',{48,'1x',100}, ...
    'Padding',[20 12 20 10],'RowSpacing',8,'ColumnSpacing',10);
hd = uilabel(grid,'Text','LT2    /    Inverse Laplace transform','FontWeight','bold', ...
    'FontSize',16,'FontColor',navy); hd.Layout.Column = [1 2]; hd.Layout.Row = 1;
badge = uilabel(grid,'Text','','FontSize',12,'FontColor',teal, ...
    'HorizontalAlignment','right','FontWeight','bold');
badge.Layout.Row=1; badge.Layout.Column=3;
lbl = uilabel(grid,'Text','F(s) =','FontSize',16,'FontColor',navy);
lbl.Layout.Row=2; lbl.Layout.Column=1;
entry = uieditfield(grid,'text','Value',start,'FontName','Consolas','FontSize',16, ...
    'BackgroundColor',paper,'FontColor',navy, ...
    'Tooltip','Use * for products, ^ for powers, and exp(-d*s) for a delay.');
entry.Layout.Row=2; entry.Layout.Column=2;
entry.ValueChangedFcn=@edited;
go = uibutton(grid,'Text','Solve','BackgroundColor',teal,'FontColor',paper, ...
    'FontWeight','bold','FontSize',15,'ButtonPushedFcn',@solveIt);
go.Layout.Row=2; go.Layout.Column=3;
answer = uipanel(grid,'BorderType','none','BackgroundColor',pale,'Scrollable','off');
answer.Layout.Row=3; answer.Layout.Column=[1 3];
body = uipanel(grid,'BorderType','none','BackgroundColor',paper, ...
    'Scrollable','off');
body.Layout.Row=4; body.Layout.Column=[1 3];
win.Visible='on';
drawnow
solveIt([],[])

    function edited(~,~)
        delete(body.Children);delete(answer.Children);
        badge.Text='Press Solve';
    end

    function solveIt(~,~)
        if ~isvalid(win) || strcmp(go.Enable,'off'), return; end
        go.Enable='off';entry.Enable='off'; go.Text='Solving'; badge.Text='';
        delete(body.Children); delete(answer.Children);
        drawnow
        try
            [result,list,flag,parsed] = compute(entry.Value,@showAnswer);
            if ~isvalid(win), return; end
            if ~isempty(result) && strcmp(flag,'Verified')
                showAnswer(result)
            end
            question=['F(s) = ' tex(parsed)];
            if numel(list)>1 && strcmp(list{2},question),list(2)=[];end
            paint(body,[{'#What MATLAB read',question} list(:).'],navy,teal)
            badge.Text=flag;
        catch err
            if ~isvalid(win), return; end
            badge.Text='Check input';
            paint(body,{['!' err.message]; ...
                '!Use s, * for multiplication, ^ for powers and exp(-d*s) for a delay.'},navy,teal)
        end
        if isvalid(win), go.Enable='on';entry.Enable='on'; go.Text='Solve'; end
    end

    function showAnswer(expr)
        if ~isvalid(win), return; end
        delete(answer.Children)
        showFormula(answer,['f(t) = ' tex(expr)],'ANSWER',navy,teal)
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

function F = readInput(raw)
if isa(raw,'symfun'), raw=formula(raw); end
if ischar(raw) || (isstring(raw) && isscalar(raw))
    raw = regexprep(strtrim(char(raw)),'^\s*[A-Za-z]\w*(\s*\(\s*s\s*\))?\s*=\s*','');
    raw = regexprep(raw,';\s*$','');
    raw = strrep(strrep(raw,char(8722),'-'),char(960),'pi');
    raw = strrep(strrep(strrep(raw,'.*','*'),'./','/'),'.^','^');
    if isempty(raw) || ~isempty(regexp(raw,'[^a-zA-Z0-9_\s.+*/^()-]','once'))
        error('Enter one expression in s. Use ordinary parentheses and explicit products.')
    end
    % Parse symbolic mathematics only, never evaluate MATLAB commands.
    fun = regexp(raw,'([a-zA-Z]\w*)\s*\(','tokens');
    allowed = {'exp','sqrt','sin','cos','sinh','cosh','log','tan','atan','abs'};
    for k=1:numel(fun)
        if ~any(strcmp(fun{k}{1},allowed))
            error('Check the function name or insert * before the parenthesis.')
        end
    end
    try
        F = str2sym(raw);
    catch
        error('Check the parentheses, powers and multiplication signs in F(s).')
    end
else
    F = sym(raw);
end
if ~isscalar(F) || has(F,sym('t'))
    error('Use a single expression in s. Reserve t for the answer.')
end
if ~has(F,sym('s')) && ~isempty(symvar(F))
    error('The expression must contain s. Enter the formula instead of a workspace name.')
end
end

function [y,steps,status,F] = compute(raw,preview)
F = readInput(raw); s = sym('s'); t = sym('t');
% Put the direct result on screen before doing the partial fractions.
y = ilaplace(F,s,t);
direct = ~hasSymType(y,'ilaplace');
if direct && ~isempty(preview), preview(y); end
status = 'Direct only';
try
    [derived,steps] = derive(F,s,t);
catch err
    if ~direct, rethrow(err); end
    steps = {'#MATLAB inverse only'; ['!' err.message]; ...
        '!Full working is available for strictly proper rational functions and sums with nonnegative delays.'};
    return
end
if ~direct
    y=derived;
    if ~isempty(preview), preview(y); end
end
% Forward-transform the worked result if it differs from the direct form.
if direct && same(y,derived)
    status='Verified';
else
    try
        ry = simplify(laplace(y,t,s)-F);
        rd = simplify(laplace(derived,t,s)-F);
        if zero(ry) && zero(rd)
            status='Verified';
        else
            status='Review';
            steps{end+1}='!MATLAB could not confirm that the worked and direct forms agree.';
        end
    catch
        status='Review';
        steps{end+1}='!The comparison of the two equivalent-looking forms was inconclusive.';
    end
end
if strcmp(status,'Verified')
    % Keep a common H(t-d) outside the whole delayed contribution.
    y = derived;
end
if any(hasSymType(y,'heaviside')) || hasSymType(derived,'heaviside')
    steps{end+1}='!At the switching instant LT2 uses H(0) = 1. MATLAB defaults to 1/2. This does not affect the transform.';
end
end

function [total,steps] = derive(F,s,t)
[delays,parts] = separateDelays(F,s);
total = sym(0); steps={};
if isempty(delays)
    steps={'#1   Zero input';'F(s)=0 \quad\Longrightarrow\quad f(t)=0'};
    return
end
multi = numel(delays)>1;
shifted = multi || ~zero(delays(1));
count=0;
if shifted
    count=1;
    steps={'#1   Separate the delay factors';['F(s) = ' tex(F)]};
    group='';
    for k=1:numel(delays)
        [G,~]=names(k,multi,shifted);
        if k>1, group = [group ' + ']; end %#ok<AGROW>
        if ~zero(delays(k)), group = [group tex(exp(-delays(k)*s)) '\,']; end %#ok<AGROW>
        group=[group G '(s)']; %#ok<AGROW>
    end
    steps{end+1}=['F(s) = ' group];
end
for k=1:numel(delays)
    [G,g]=names(k,multi,shifted);
    d=delays(k); R=simplifyFraction(parts(k));
    if zero(R), continue; end
    [N,D]=numden(R);
    try
        n=polynomialDegree(N,s); m=polynomialDegree(D,s);
    catch
        error('This factor is outside the rational transform table.')
    end
    if ~isfinite(n) || ~isfinite(m) || n>=m
        error('This expression can contain an impulse or an impulse derivative.')
    end
    count=count+1;
    prefix='';
    if multi, prefix = ['Group ' num2str(k) '    /    ']; end
    P=partfrac(R,s);
    [rows,normalized]=tableRows(P,s);
    if ~zero(simplifyFraction(sum(rows)-R)), error('Could not verify the decomposition.'); end
    pre=setup(N,D,s);
    if ~isempty(pre)
        head='Partial fractions';
    elseif numel(rows)>1 || ~isequal(R,rows(1))
        head='Rearrange for the transform table';
    else
        head='Identify the table entry';
    end
    steps{end+1}=['#' num2str(count) '   ' prefix head]; %#ok<AGROW>
    left=[G '(s) = '];
    if ~isempty(pre)
        steps{end+1}=[left tex(R) ' = ' pre{1}]; %#ok<AGROW>
        for h=2:numel(pre), steps{end+1}=pre{h}; end %#ok<AGROW>
        steps{end+1}=[left signedSum(rows)]; %#ok<AGROW>
    elseif ~isequal(R,rows(1)) || numel(rows)>1
        steps{end+1}=[left tex(R) ' = ' signedSum(rows)]; %#ok<AGROW>
    else
        steps{end+1}=[left tex(R)]; %#ok<AGROW>
    end
    count=count+1;
    steps{end+1}=['#' num2str(count) '   Invert each term']; %#ok<AGROW>
    base=sym(0);
    for j=1:numel(rows)
        v=ilaplace(rows(j),s,t);
        if hasSymType(v,'ilaplace'),error('One table entry could not be inverted.'); end
        lhs = tex(rows(j));
        if ~isempty(normalized{j})
            lhs=[lhs ' = ' normalized{j}]; %#ok<AGROW>
        end
        steps{end+1}=[lhs ' \quad\longleftrightarrow\quad ' tex(v)]; %#ok<AGROW>
        base=base+v;
    end
    steps{end+1}=[g '(t) = ' tex(base)]; %#ok<AGROW>
    if zero(d)
        term=base;
    else
        count=count+1;
        steps{end+1}=['#' num2str(count) '   Second shift theorem']; %#ok<AGROW>
        arg=tex(t-d);
        tag='f(t)';
        if multi, tag=['f_{' num2str(k) '}(t)']; end
        H=['H\left(' arg '\right)'];
        steps{end+1}=[tag ' = ' H '\,' g '\left(' arg '\right)' ...
            '\qquad d = ' tex(d)]; %#ok<AGROW>
        % Insert t-d as text first. MATLAB can otherwise cancel phases.
        marker=sym('LTshiftarg');
        rawTime=tex(subs(base,t,marker));
        rawTime=strrep(rawTime,['\left(' tex(marker) '\right)'],['\left(' arg '\right)']);
        rawTime=strrep(rawTime,tex(marker),['\left(' arg '\right)']);
        steps{end+1}=[tag ' = ' H '\left[' rawTime '\right]']; %#ok<AGROW>
        term=heaviside(t-d)*subs(base,t,t-d);
        if ~multi && ~strcmp(rawTime,tex(subs(base,t,t-d)))
            steps{end+1}=[tag ' = ' tex(term)]; %#ok<AGROW>
        end
    end
    total=total+term;
end
if multi
    steps{end+1}=['#' num2str(count+1) '   Add the contributions'];
    steps{end+1}=['f(t) = ' tex(total)];
end
end

function [G,g] = names(k,multi,shifted)
if multi
    G=['G_{' num2str(k) '}']; g=['g_{' num2str(k) '}'];
elseif shifted
    G='G'; g='g';
else
    G='F'; g='f';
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

function [delays,parts] = separateDelays(F,s)
% Distribute sums, remove exponential factors, then regroup like delays.
terms = summands(expand(F,'ArithmeticOnly',true));
delays = sym([]); parts = sym([]);
for j = 1:numel(terms)
    z = terms{j};
    if zero(z), continue; end
    E = findSymType(z,'exp');
    plain = z;
    for h = 1:numel(E)
        if has(E(h),s), plain = subs(plain,E(h),1); end
    end
    if isequal(plain,z)
        d = sym(0);
    else
        if zero(plain), error('A delay must be a multiplicative factor.'); end
        % The negative logarithmic derivative of exp(-d*s) equals d.
        ratio = simplify(z/plain);
        d = simplify(-diff(ratio,s)/ratio);
        if has(d,s) || ~isAlways(d >= 0,'Unknown','false')
            error(['Expected exp(-d*s) with nonnegative d. For a symbolic ' ...
                   'delay, declare it positive before defining F.'])
        end
    end
    R = simplify(z*exp(d*s));
    if ~zero(simplify(exp(-d*s)*R-z))
        error('Unable to verify this delay factor.')
    end
    idx = 1;
    while idx <= numel(delays) && ~zero(delays(idx)-d), idx = idx+1; end
    if idx > numel(delays)
        delays(idx) = d; parts(idx) = R;
    else
        parts(idx) = parts(idx)+R;
    end
end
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
