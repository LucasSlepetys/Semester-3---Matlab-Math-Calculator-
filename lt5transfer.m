function [T,steps,r]=lt5transfer(mode,rows,extra,candidate)
%LT5TRANSFER   Transfer functions of scalar LTI systems at rest.
% Press Run for the offline app. Requires Symbolic Math Toolbox only.
% [T,steps,r] = lt5transfer('ode',"3*y''+4*y'+y=2*u(t)")
% [T,steps,r] = lt5transfer('ode',["x'+a*x=u(t)"; "y'+b*y=k*x(t)"])
% [T,steps,r] = lt5transfer('series',{'K','(s+1)/(s+5)'})
% [T,steps,r] = lt5transfer('negative','G','J','G/(1+G*J)')
% [T,steps,r] = lt5transfer('positive','2/(s+5)','1/2')
% [T,steps,r] = lt5transfer('delay','9/4','-2','-2*exp(-9*s/4)')
%
% A row is an equation or one forward gain. List rows in signal order.
% ODE: use single-letter signals, primes before (t), explicit products.
% Constant coefficients and orders 0 to 6. Put one signal on each side.
% Use (t) to distinguish signals from symbolic parameters. No initial energy.
% Blocks: scalar algebra in s, one outer loop. A symbol like G may stand
% for a whole block. Return gain extra defaults to 1. Sign comes from mode.
% Delay: one nonnegative duration in seconds (e.g. 'L/v'), extra = gain.
% In ode/series pass [] in place of extra. Candidate is always optional.
% r.preview contains the parsed problem, r.stages the individual gains,
% r.forward the chain, r.checks the residuals and r.comparison the verdict.
% Ratios are formal identities where defined. No stability inference.
% LT5 pp. 7-9, 12, 16, 18-22, 25, 30-35, 37-41. Formula PDF pp. 3, 6-7.
if nargin==0,openLT5();return;end
if nargin<2,error('Choose a mode and provide its input.');end
if nargin<3,extra=[];end
if nargin<4,candidate=[];end
mode=validatestring(mode,{'ode','series','negative','positive','delay'});
if ischar(rows),rows=string(cellstr(rows));end
rows=strip(splitlines(join(reshape(string(rows),[],1),newline,1)));
rows(rows=="")=[];
n=numel(rows);
if n==0 || n>30,error('Enter 1 to 30 nonempty rows in signal order.');end
loop=any(strcmp(mode,{'negative','positive'}));
delay=strcmp(mode,'delay');ode=strcmp(mode,'ode');
if loop || delay
    if isempty(extra),extra=1;end
elseif ~isempty(extra)
    error('The extra argument applies only to a feedback path or delay. Use [] here.')
end
s=sym('s');r.mode=mode;r.H=sym(0);r.sign='';r.delay=[];r.gain=[];
r.stages=sym(zeros(1,n));r.names=[{'u'} arrayfun(@(k)sprintf('w%d',k),1:n-1,'UniformOutput',false) {'y'}];
r.equations=struct([]);r.candidate=[];r.comparison='Unchecked';
preview={'#What MATLAB read','!Scalar LTI system at rest. Time in seconds, s in inverse seconds.'};
steps={};checks={'#System identity'};tex=@latex;
if delay
    if n~=1,error('Duration needs one expression in seconds, such as 7/3 or L/v.');end
    d=readGain(rows(1),'Duration');k=readGain(extra,'Gain');
    if has(d,s)||has(k,s),error('Duration and gain must be constants independent of s.');end
    if isAlways(d<0,'Unknown','false'),error('Duration must be nonnegative.');end
    r.delay=d;r.gain=k;
    preview=[preview {['d=' tex(d) '\ \mathrm{s},\quad k=' tex(k)],...
        '!Delay d must be nonnegative. A symbolic duration is assumed to satisfy this condition.',...
        'y(t)=k\,u(t-d)H(t-d)'}];
    T=k*exp(-d*s);r.stages=T;
    steps={'#Time shift','!The input is causal. Shift the entire waveform and its switch together.',...
        'U(s)=\mathcal{L}\{u(t)H(t)\}',...
        'Y(s)=k\,\mathcal{L}\{u(t-d)H(t-d)\}',...
        'Y(s)=k\,e^{-ds}U(s)',...
        ['Y(s)=(' tex(k) ')e^{-(' tex(d) ')s}U(s)'],...
        ['T(s)=\frac{Y(s)}{U(s)}=' tex(T)]};
    res=T*exp(d*s)-k;
    checks=[checks {'!Undo the delay algebraically and compare the remaining gain.',...
        ['e^{ds}T(s)-k=' tex(simplify(res))]}];
else
    if ode
        preview{end+1}='!All required values at 0 minus are zero, including any input derivatives.';
        pp=sym(1);qq=sym(1);
    end
    for j=1:n
        ij=num2str(j);label=['G_{' ij '}'];
        if ode
            try
                a=lt5parse(char(rows(j)));
            catch err
                error('Equation %d. %s',j,err.message)
            end
            if j>1 && ~strcmp(a.in,r.names{j})
                error('Equation %d must be driven by %s(t), the previous output.',j,r.names{j})
            end
            r.names{j}=a.in;
            if any(strcmpi(a.out,r.names(1:j))),error('Equation %d repeats a signal. Use distinct nodes in cascade order.',j);end
            r.names{j+1}=a.out;
            if j==1,r.equations=a;else,r.equations(j)=a;end
            r.stages(j)=a.Q/a.P;
            pp=pp*a.P;qq=qq*a.Q;
            tline=[a.lhs '=' a.rhs];
            ic=[restIC(a.out,a.n) restIC(a.in,a.m)];
            preview{end+1}=tline; %#ok<AGROW>
            if ~isempty(ic),preview{end+1}=strjoin(ic,',\\quad ');end %#ok<AGROW>
            x=upper(a.out);u=upper(a.in);
            steps=[steps {['#Stage ' ij '   /   ' a.in ' to ' a.out],...
                [a.in '(t)\ \longrightarrow\ ' a.out '(t)'],tline,...
                '\mathcal{L}\{v^{(j)}(t)\}=s^jV(s)\quad\mathrm{at\ rest}',...
                ['(' tex(a.P) ')' x '(s)=(' tex(a.Q) ')' u '(s)'],...
                [label '(s)=\frac{' x '(s)}{' u '(s)}=\frac{' tex(a.Q) '}{' tex(a.P) '}=' tex(r.stages(j))]}]; %#ok<AGROW>
        else
            r.stages(j)=readGain(rows(j),['Forward block ' ij]);
            preview{end+1}=[label '(s)=' tex(r.stages(j))]; %#ok<AGROW>
        end
    end
    if ode
        allNames=string(r.names);
        if any(ismember(string(symvar([r.equations.P r.equations.Q])),allNames),'all')
            error('Use different letters for signal names and constant parameters.')
        end
    end
    G=prod(r.stages);
    from=upper(r.names{1});to=upper(r.names{end});
    if n>1 || ~ode
        steps=[steps {'#Forward path','!Each block acts on the previous output. Multiply in signal order.'}];
        if loop,steps{end+1}='V_{0}=E';else,steps{end+1}=['V_{0}=' from];end
        piece=sym(1);
        for j=1:n
            piece=piece*r.stages(j);
            if j>1 && mod(j-1,4)==0,steps{end+1}=['#Forward path   /   from stage ' num2str(j)];end %#ok<AGROW>
            steps{end+1}=['V_{' num2str(j) '}=G_{' num2str(j) '}V_{' num2str(j-1) '}=\left(' tex(piece) '\right)V_{0}']; %#ok<AGROW>
        end
        steps{end+1}=[to '=V_{' num2str(n) '},\quad G=\prod_{i=1}^{' num2str(n) '}G_i=' tex(G)];
    end
    if loop
        r.H=readGain(extra,'Return block');H=r.H;
        if strcmp(mode,'negative'),r.sign='-';op='+';sg=-1;else,r.sign='+';op='-';sg=1;end
        den=simplify(1-sg*G*H);
        if isequal(den,sym(0)),error('This loop has an identically zero denominator. Check the summing sign and gains.');end
        T=simplifyFraction(G/den);
        preview=[preview {['H(s)=' tex(H) ',\quad E=U' r.sign 'H Y'],...
            ['Y=\left(' tex(G) '\right)E']}];
        steps=[steps {'#Eliminate the internal signal',...
            ['E=U' r.sign 'HY,\quad Y=GE'],...
            ['Y=G(U' r.sign 'HY)'],...
            ['Y' op 'GHY=GU'],...
            ['(1' op 'GH)Y=GU'],...
            ['T=\frac{Y}{U}=\frac{G}{1' op 'GH}'],...
            ['T=\frac{' tex(G) '}{1' op '\left(' tex(G) '\right)\left(' tex(H) '\right)}'],...
            ['T(s)=' tex(T)]}];
        res=T-G*(1+sg*H*T);
        checks=[checks {'!Set the external input transform to 1 and substitute the result back into the original loop.',...
            ['T-G(1' r.sign 'HT)=' tex(simplify(res))]}];
    else
        T=simplifyFraction(G);
        if ~ode,preview{end+1}='!Open path. The output of each row feeds the next.';end
        steps=[steps {'#Equivalent block',...
            [to '(s)=\left(' tex(G) '\right)' from '(s)'],...
            ['T(s)=\frac{' to '(s)}{' from '(s)}=' tex(T)]}];
        if ode
            res=pp*T-qq;
            checks=[checks {'!Check the original output and input polynomials before cancelling factors.',...
                'P=\prod_i P_i,\quad Q=\prod_i Q_i',...
                ['(' tex(pp) ')T-(' tex(qq) ')=' tex(simplify(res))]}];
        else
            acc=sym(1);
            for j=n:-1:1,acc=simplify(acc*r.stages(j));end
            res=T-acc;
            checks=[checks {'!Multiply back from the last block and compare the result.',...
                ['T-\prod_i G_i=' tex(simplify(res))]}];
        end
    end
end
r.forward=prod(r.stages);r.T=T;
r.resultLines={['T(s)=\frac{' upper(r.names{end}) '(s)}{' upper(r.names{1}) '(s)}=' tex(T)]};
r.verified=isAlways(simplify(res)==0,'Unknown','false');
if r.verified,checks{end+1}='!Verified wherever the original expressions are defined.';
else,checks{end+1}='!Inconclusive. Inspect the remaining residual.';end
checks{end+1}='!A transfer identity does not establish stability. Keep any original restrictions on parameters.';
if ~isempty(candidate) && strlength(strip(string(candidate)))>0
    v=readGain(candidate,'Your answer');r.candidate=v;
    preview=[preview {'#Your answer',['T_{\mathrm{you}}(s)=' tex(v)]}];
    diffT=simplify(v-T);
    [r.comparison,msg]=judge(diffT,T,v);
    checks=[{['#Your answer   /   ' r.comparison],['T_{\mathrm{you}}(s)=' tex(v)],...
        ['T_{\mathrm{you}}-T=' tex(diffT)],['!' msg]} checks];
end
r.steps=steps;r.preview=preview;r.checks=checks;
end

function c=restIC(name,n)
c={};
if n>0,c{1}=[name '(0^-)=0'];end
if n>1,c{2}=[name '''(0^-)=0'];end
if n>2,c{3}=[name '^{(j)}(0^-)=0,\quad 2\leq j\leq ' num2str(n-1)];end
end

function [v,why]=judge(d,a,b)
if isAlways(d==0,'Unknown','false')
    v='Correct';why='The symbolic difference vanishes wherever both expressions are defined.';return
end
v='Inconclusive';why='No identity or exact counterexample was established.';
vars=symvar([a b]);
for j=1:4
    try
        x=sym(j+(1:numel(vars)));p=a;q=b;
        if ~isempty(vars),p=subs(a,vars,x);q=subs(b,vars,x);end
        if ~(isfinite(double(p)) && isfinite(double(q))),continue;end
        if isAlways(p~=q,'Unknown','false')
            v='Incorrect';why='The expressions disagree';
            if isempty(vars),why=[why ' as constants.'];else
                pairs=arrayfun(@(k)[char(vars(k)) '=' char(x(k))],1:numel(vars),'UniformOutput',false);
                why=[why ' at ' strjoin(pairs,', ') '.'];
            end
            return
        end
    catch
        % A pole or an undecidable substitution is not evidence of error.
    end
end
end

function val=readGain(raw,field)
try
    % Abstract blocks may be typed G, G(s), G1 or G1(s).
    z=regexprep(char(string(raw)),'\<([A-Z]\d*)\(s\)','$1');
    val=lt5expr(z);
catch err
    error('%s. %s',field,err.message)
end
end

function v=lt5expr(raw)
z=strtrim(char(string(raw)));
if isempty(z) || size(z,1)~=1 || numel(z)>450 || isempty(regexp(z,'^[a-zA-Z0-9.+*/^() \t-]+$','once'))
    error('Use a single scalar expression, explicit * and parentheses. No assignment or matrix syntax.')
end
if ~isempty(regexp(z,'(?<!\w)(?:t|i|j|Inf|NaN|inf|nan|true|false)\>','once'))
    error('Use s for the transform variable. Names t, i, j and nonfinite values are reserved.')
end
if ~isempty(regexp(z,'(?<![A-Za-z0-9])(?!(?:exp|sqrt)\s*\()[a-zA-Z]\w*\s*\(|\)\s*[(\w]|\d\s*[a-zA-Z]|\d\s*\(|\*\*|//|\.\D|\^\s*\d{3,}','once'))
    error('Check multiplication and grouping. Use * for products, ^ for powers, exp(...) or sqrt(...).')
end
try
    v=str2sym(z);
    if ~isscalar(v)||~isa(v,'sym') || ~isempty(regexp(char(v),'\<(NaN|Inf|undefined|infinity|zoo)\>','once'))
        error('Invalid expression.')
    end
    if isempty(symvar(v)) && (~isfinite(double(v)) || ~isreal(double(v)))
        error('Invalid constant.')
    end
catch
    error('Check parentheses, signs and denominators. Use finite real constants and explicit products.')
end
end

function a = lt5parse(row)
% One zero-state equation. A prime or (t) marks a signal unambiguously.
row = strtrim(char(row));
if ~isempty(regexp(row,'[\w.]\s+[\w.]','once')) || contains(row,'zzd')
    error('Use * between factors. Names containing zzd are reserved.')
end
sides = regexp(regexprep(row,'\s+',''),'=','split');
if numel(sides)~=2 || any(cellfun(@isempty,sides))
    error('Enter one equation per line with the output on the left and input on the right.')
end
s = sym('s');
v = sym(zeros(1,7));
for j=0:6, v(j+1)=sym(['zzd' int2str(j)]); end
signal = cell(1,2); polys = cell(1,2); math = cell(1,2);
order = zeros(1,2); ids = cell(1,2);
for k=1:2
    z = sides{k};
    [lo,hi,tok] = regexp(z,'[A-Za-z][A-Za-z0-9_]*''*(?:\(t\))?','start','end','match');
    names = regexprep(tok,'''|\(t\)','');
    if isempty(names) || any(ismember(names,{'t','s'}))
        error('Use one signal on each side and constant coefficients. Reserve s and t for the transform and time.')
    end
    ids{k} = names;
    marked = unique(names(~strcmp(tok,names)));
    if isempty(marked)
        name = names{end};
        if numel(unique(names))>1 && (z(lo(end)-1)~='*' || any(z(hi(end)+1:end)~=')'))
            error('Mark the signal with (t), for example k*u(t).')
        end
    elseif numel(marked)==1
        name = marked{1};
    else
        error('Use only one signal on each side of the equation.')
    end
    if ~isscalar(name) || ismember(name,'ij')
        error('Use a single letter for each signal, excluding i, j, s and t.')
    end
    signal{k} = name;
    % Work backwards to keep the original indices valid.
    for j=fliplr(find(strcmp(names,name)))
        d = sum(tok{j}==char(39));
        if d>6, error('Enter at most six primes before (t).'); end
        z = [z(1:lo(j)-1) char(v(d+1)) z(hi(j)+1:end)];
    end
    e = lt5expr(z);
    c = simplify(jacobian(e,v));
    if any(has(c,v),'all') || ~isAlways(simplify(e-c*v.')==0,'Unknown','false')
        error('Each side must be linear in one signal and its derivatives, without a separate constant term.')
    end
    last = find(~isAlways(c==0,'Unknown','false'),1,'last');
    if isempty(last)
        if k==1, error('The output side cancels to zero. Check the equation.'); end
        last = 1;
    end
    order(k) = last-1;
    polys{k} = sum(c(1:last).*s.^(0:last-1));
    math{k} = latex(e);
    for d=0:order(k)
        math{k} = strrep(math{k},latex(v(d+1)),[name repmat(char(39),1,d) '(t)']);
    end
end
if any(strcmp(ids{1},signal{2})) || any(strcmp(ids{2},signal{1})) || strcmpi(signal{1},signal{2})
    error('Use distinct input and output letters. Neither may occur as a coefficient or on both sides.')
end
a.out=signal{1}; a.in=signal{2}; a.P=polys{1}; a.Q=polys{2};
a.lhs=math{1}; a.rhs=math{2}; a.n=order(1); a.m=order(2);
end

function lt5diagram(ax,r,page,scale)
% Compact diagrams use the same stage numbers as the calculation.
ink=[.10 .18 .27]; teal=[.04 .39 .36]; pale=[.90 .97 .95];
blue=[.12 .32 .61]; rust=[.68 .23 .07]; white=[1 1 1];
fs=round(14*scale); n=numel(r.stages);
cla(ax,'reset'); ax.Toolbar.Visible='off'; disableDefaultInteractivity(ax)
hold(ax,'on'); ax.Color=white;
if strcmp(r.mode,'delay') && isempty(symvar([r.delay r.gain]))
    d=double(r.delay); k=double(r.gain);
    if isreal(d) && isreal(k) && isfinite(d) && isfinite(k) && ...
            (d==0 || d>=1e-100) && d<1e100 && abs(k)<1e100
        span=d; if span==0, span=1; end
        x=[-.22 2.1]*span; y=[min(0,k) max(1,k)];
        ax.FontSize=round(12*scale);ax.XColor=ink;ax.YColor=ink;
        ax.GridColor=ink;ax.GridAlpha=.14;grid(ax,'on')
        xlim(ax,x); ylim(ax,y+[-.18 .22]*diff(y))
        p=plot(ax,[x(1) d d x(2)],[0 0 k k],'-','Color',teal,'LineWidth',3);
        q=plot(ax,[x(1) 0 0 x(2)],[0 0 1 1],'--','Color',blue,'LineWidth',1.8);
        plot(ax,0,1,'o','Color',blue,'MarkerFaceColor',white,'MarkerSize',8)
        plot(ax,d,k,'o','Color',teal,'MarkerFaceColor',teal,'MarkerSize',5)
        xlabel(ax,'Time t (s)','Color',ink); ylabel(ax,'Amplitude','Color',ink)
        title(ax,'Unit step through the delay','Color',ink,'FontSize',fs)
        legend(ax,[q p],{'Input','Output'},'Location','northoutside', ...
            'Orientation','horizontal','Box','off','TextColor',ink,'FontSize',fs-1);
        return
    end
end
axis(ax,'off'); xlim(ax,[0 100]); ylim(ax,[0 100]);
if strcmp(r.mode,'delay')
    label(50,90,'Time shift and gain',teal)
    arrow(4,67,37,67); block(50,67,26,'d,  k'); arrow(63,67,96,67)
    label(20,75,'u(t)',ink); label(80,75,'k u(t - d)',ink)
    label(50,42,'Transfer function',teal)
    arrow(4,20,34,20); block(50,20,32,'k e^{-d s}'); arrow(66,20,96,20)
    label(19,28,'U(s)',ink); label(81,28,'Y(s)',ink)
    return
end
if ~isempty(r.sign)
    if strcmp(r.sign,'-'), cap='Negative feedback'; else, cap='Positive feedback'; end
    label(50,94,cap,teal)
    arrow(2,73,18,73); arrow(24,73,41,73); block(51,73,20,'G')
    arrow(61,73,98,73); label(8,81,signal(1,true),ink)
    label(33,81,'E',ink); label(90,81,signal(n+1,true),ink)
    rectangle(ax,'Position',[18 69 6 8],'Curvature',[1 1], ...
        'FaceColor',white,'EdgeColor',ink,'LineWidth',1.6)
    label(16,78,'+',ink); label(27,65,r.sign,rust)
    plot(ax,[78 78],[73 48],'-','Color',ink,'LineWidth',1.6)
    plot(ax,78,73,'o','MarkerSize',6,'Color',ink,'MarkerFaceColor',ink)
    arrow(78,48,61,48); arrow(41,48,21,48,false); arrow(21,48,21,69)
    ret='H'; if isequal(r.H,sym(1)), ret='1'; end
    block(51,48,20,ret)
    finish(27,11)
else
    ids=(page-1)*3+1:min(3*page,n);
    if strcmp(r.mode,'ode')
        chain(94,77,false,'Time domain  /  ODE rows')
        chain(61,44,true,'Laplace domain')
        finish(28,11)
    else
        chain(88,65,true,'Forward path')
        finish(39,17)
    end
end
    function finish(yt,y)
        label(50,yt,'Equivalent system',teal)
        arrow(6,y,38,y); block(50,y,24,'T(s)'); arrow(62,y,94,y)
        label(22,y+7,signal(1,true),ink); label(78,y+7,signal(n+1,true),ink)
    end
    function chain(yt,y,freq,caption)
        label(50,yt,caption,teal)
        centres=50+((1:numel(ids))-(numel(ids)+1)/2)*29;
        left=2;
        for j=1:numel(ids)
            mid=centres(j);
            if freq, tag=sprintf('G_{%d}',ids(j)); else, tag=num2str(ids(j)); end
            arrow(left,y,mid-7,y); block(mid,y,14,tag)
            label((left+mid-7)/2,y+7,signal(ids(j),freq),ink)
            left=mid+7;
        end
        arrow(left,y,98,y)
        label((left+98)/2,y+7,signal(ids(end)+1,freq),ink)
    end
    function tag=signal(idx,freq)
        tag=char(r.names{idx});
        if numel(tag)>3 || contains(tag,'_'), tag=sprintf('x_{%d}',idx-1); end
        if freq, tag=upper(tag); else, tag=[tag '(t)']; end
    end
    function label(x,y,str,c)
        sz=fs;
        if strcmp(str,'-') || strcmp(str,'+'),sz=fs+5;end
        text(ax,x,y,str,'Interpreter','tex','HorizontalAlignment','center', ...
            'VerticalAlignment','middle','FontSize',sz,'FontWeight','bold','Color',c)
    end
    function block(x,y,w,str)
        rectangle(ax,'Position',[x-w/2 y-6 w 12],'Curvature',.15, ...
            'FaceColor',pale,'EdgeColor',teal,'LineWidth',1.6)
        label(x,y,str,teal)
    end
    function arrow(x,y,x2,y2,head)
        plot(ax,[x x2],[y y2],'-','Color',ink,'LineWidth',1.5)
        if nargin==5 && ~head, return; end
        v=[x2-x;y2-y]; v=v/norm(v); a=[x2;y2]+[v [-v(2);v(1)]]*[0 -2 -2;0 1.25 -1.25];
        patch(ax,a(1,:),a(2,:),ink,'EdgeColor',ink)
    end
end

function openLT5()
ink=[.079 .15 .24];muted=[.28 .36 .43];teal=[.005 .39 .36];
white=[1 1 1];gray=[.935 .955 .97];pale=[.89 .965 .945];red=[.69 .18 .08];
screen=get(groot,'ScreenSize');
w=min(1360,screen(3)-70);h=min(800,screen(4)-115);
win=uifigure('Name','LT5    |    Transfer functions and block diagrams','Tag','SDU_LT5',...
    'AutoResizeChildren','off','Color',white,'Visible','off','Position',[40 55 w h]);
movegui(win,'center')
layout=uigridlayout(win,[1 2],'Padding',[0 0 0 0],'ColumnSpacing',0,...
    'ColumnWidth',{340,'1x'},'BackgroundColor',white);
form=uigridlayout(layout,[3 1],'Padding',[14 12 14 12],...
    'RowHeight',{35,'1x',40},'RowSpacing',9,'BackgroundColor',gray);
bar=uigridlayout(form,[1 2],'Padding',[0 0 0 0],'ColumnWidth',{'1x',74},...
    'ColumnSpacing',8,'BackgroundColor',gray);
keys={'ode','series','negative','positive','delay'};
mode=uidropdown(bar,'Items',{'ODE or cascade','Series blocks','Negative feedback','Positive feedback','Transport delay'},...
    'ItemsData',keys,'FontSize',14,'BackgroundColor',white,'FontColor',ink,...
    'Tag','mode','ValueChangedFcn',@switchMode);
btn(bar,'Demo',@demo,white,teal,'demo');
fields=uigridlayout(form,[9 1],'Padding',[0 0 14 0],'RowSpacing',6,...
    'Scrollable','on','BackgroundColor',gray);
heading=note(fields,'',16,ink,true);
hint=note(fields,'',13,muted,false);
pieces=area(fields,'pieces');
auxLabel=note(fields,'',14,ink,true);
aux=area(fields,'extra');
note(fields,'Check my T(s)   /   optional',14,ink,true);
candidate=area(fields,'candidate');
foot=note(fields,'',13,muted,false);
note(fields,'Use * and ^. Time in seconds. Zero initial conditions. Requires Symbolic Math Toolbox.',13,muted,false);
go=btn(form,'Solve',@solve,teal,white,'solve');go.FontSize=16;
out=uigridlayout(layout,[4 1],'Padding',[14 12 14 12],'RowSpacing',9,...
    'RowHeight',{34,36,32,'1x'},'BackgroundColor',white);
head=uigridlayout(out,[1 3],'Padding',[0 0 0 0],'ColumnSpacing',6,...
    'ColumnWidth',{'1x',84,54},'BackgroundColor',white);
state=note(head,'',15,teal,true);state.Tag='status';
editBtn=btn(head,'Inputs',@(~,~)toggle(true),gray,ink,'edit');
larger=btn(head,'A +',@scale,gray,ink,'scale');larger.Tooltip='Toggle larger equations and explanations.';
tabs=uigridlayout(out,[1 4],'Padding',[0 0 0 0],'ColumnSpacing',6,...
    'ColumnWidth',{'1x','1x','1x','1x'},'BackgroundColor',white);
names={'Answer','Working','Checks','Diagram'};tab=cell(1,4);
for k=1:4
    tab{k}=btn(tabs,names{k},@(~,~)show(k,1),gray,ink,names{k});
end
nav=uigridlayout(out,[1 3],'Padding',[0 0 0 0],'ColumnSpacing',6,...
    'ColumnWidth',{64,'1x',64},'BackgroundColor',white);
prev=btn(nav,'Back',@navigate,gray,ink,'back');
picker=uidropdown(nav,'Items',{'Overview'},'FontSize',13,'BackgroundColor',white,...
    'FontColor',ink,'Tag','section','ValueChangedFcn',@navigate);
next=btn(nav,'Next',@navigate,gray,ink,'next');
page=uipanel(out,'BorderType','none','BackgroundColor',white,'Tag','page');
summary=[]; view=1;section=1; fs=14; busy=false; narrow=false;
cache=containers.Map('KeyType','char','ValueType','double');
widthUsed=0;heightUsed=0;showForm=true;message=''; 
win.Visible='on';drawnow
win.SizeChangedFcn=@resize;
resize([],[])
switchMode([],[])

    function h=note(parent,str,sz,col,bold)
        h=uilabel(parent,'Text',str,'FontSize',sz,'FontColor',col,'WordWrap','on','Interpreter','none');
        if bold,h.FontWeight='bold';end
    end
    function h=btn(parent,str,cb,bg,col,tag)
        h=uibutton(parent,'Text',str,'ButtonPushedFcn',cb,'FontWeight','bold',...
            'FontSize',13,'FontColor',col,'BackgroundColor',bg,'Tag',tag);
    end
    function h=area(parent,tag)
        h=uitextarea(parent,'FontName','Consolas','FontSize',15,'FontColor',ink,...
            'BackgroundColor',white,'Tag',tag,'WordWrap','on','ValueChangedFcn',@dirty,'ValueChangingFcn',@dirty);
    end
    function switchMode(~,~)
        showAux=~ismember(mode.Value,{'ode','series'});
        aux.Visible=showAux;auxLabel.Visible=showAux;
        if showAux
            fields.RowHeight={'fit','fit',86,'fit',54,'fit',60,'fit','fit'};
        else
            fields.RowHeight={'fit','fit',135,0,0,'fit',70,'fit','fit'};
        end
        heading.Text='LT5    /    Forward blocks';
        hint.Text='One gain in s per line, in signal order. Use parentheses around denominators.';
        auxLabel.Text='Return gain H(s)';
        foot.Text='Enter 1 for a unity return. Use G for an abstract forward block. Choose the sign at the summing point in the menu.';
        if strcmp(mode.Value,'ode')
            heading.Text='LT5    /    Equations at rest';
            hint.Text='One linear equation per line, in cascade order. Put the output on the left. Write primes before (t).';
            foot.Text='Use single-letter signals, e.g. y'' + a*y = k*u(t). Mark signals with (t) if ambiguous. Constant coefficients, order up to 6.';
        elseif strcmp(mode.Value,'delay')
            heading.Text='LT5    /    Delay d in seconds';
            hint.Text='Enter a nonnegative duration or a ratio such as L/v. Use consistent distance and speed units.';
            auxLabel.Text='Constant gain k';
            foot.Text='Use 1 for an unchanged amplitude. Numeric inputs show a step plot. Symbolic inputs show a block diagram.';
        elseif strcmp(mode.Value,'series')
            foot.Text='Use G or G(s) for an abstract block. Each line feeds the next. Use exp(-d*s) for a delay d.';
        end
        demo([],[])
    end
    function dirty(~,~)
        if busy || (isempty(summary) && isempty(message) && startsWith(state.Text,'Edited')),return;end
        summary=[];message='';state.Text='Edited    /    press Solve';state.FontColor=muted;
        show(1,1)
    end
    function demo(~,~)
        if busy,return;end
        switch mode.Value
            case 'ode'
                pieces.Value={'3*x''+2*x=4*u(t)';'y''+5*y=x(t)'};
            case 'series'
                pieces.Value={'K';'(s+1)/(s+5)'};
            case 'negative'
                pieces.Value={'4/(s+5)'};aux.Value={'2/(s+1)'};
            case 'positive'
                pieces.Value={'1/(s+6)'};aux.Value={'1/3'};
            case 'delay'
                pieces.Value={'5/2'};aux.Value={'3/2'};
        end
        candidate.Value={''};scroll(fields,'top')
        dirty([],[])
    end
    function toggle(flag)
        showForm=flag;
        if narrow
            if flag
                delete(page.Children)
                form.Visible='on';out.Visible='off';layout.ColumnWidth={'1x',0};
            else
                form.Visible='off';out.Visible='on';layout.ColumnWidth={0,'1x'};
            end
            editBtn.Visible='on';head.ColumnWidth={'1x',64,46};
        else
            form.Visible='on';out.Visible='on';editBtn.Visible='off';head.ColumnWidth={'1x',0,50};
            layout.ColumnWidth={max(304,min(375,round(.315*win.Position(3)))),'1x'};
        end
    end
    function scale(~,~)
        if fs==14,fs=17;larger.Text='A -';else,fs=14;larger.Text='A +';end
        show(view,section)
    end
    function navigate(src,~)
        if strcmp(src.Tag,'back'),dest=section-1;elseif strcmp(src.Tag,'next'),dest=section+1;else,dest=picker.Value;end
        show(view,dest)
    end
    function resize(~,~)
        if ~isvalid(win),return;end
        narrow=win.Position(3)<790;
        toggle(showForm)
        if ~busy && (~narrow || ~showForm) && (~isempty(summary) || ~isempty(message))
            if abs(win.Position(3)-widthUsed)>2 || abs(win.Position(4)-heightUsed)>2
                show(view,section)
            end
        end
    end
    function solve(~,~)
        if busy,return;end
        busy=true;summary=[];message='';go.Enable='off';go.Text='Calculating...';
        state.Text='Calculating...';state.FontColor=muted;
        delete(page.Children);drawnow
        try
            more=[];
            if any(strcmp(mode.Value,{'negative','positive','delay'}))
                more=strtrim(strjoin(cellstr(string(aux.Value)),' '));
                if isempty(more),error('Enter %s. Use 1 for unity.',auxLabel.Text);end
            end
            own=strjoin(cellstr(string(candidate.Value)),' ');
            [~,~,s]=lt5transfer(mode.Value,pieces.Value,more,own);
            if ~isvalid(win),return;end
            summary=s;
            if s.verified,state.Text='Identity verified';state.FontColor=teal;
            else,state.Text='Check inconclusive';state.FontColor=muted;end
            if ~strcmp(s.comparison,'Unchecked')
                state.Text=['Your answer    /    ' s.comparison];
                if ~strcmp(s.comparison,'Correct'),state.FontColor=red;end
            end
        catch err
            if ~isvalid(win),return;end
            message=err.message;state.Text='Check input';state.FontColor=red;
        end
        go.Enable='on';go.Text='Solve';busy=false;
        toggle(false)
        show(1,1)
    end

    function show(whichView,number)
        if busy || ~isvalid(win),return;end
        busy=true;
        delete(page.Children)
        win.UserData=summary;
        if isempty(summary),whichView=1;end
        view=whichView;
        for i=1:4
            if view==i
                tab{i}.BackgroundColor=ink;tab{i}.FontColor=white;
            else
                tab{i}.BackgroundColor=gray;tab{i}.FontColor=ink;
            end
        end
        page.BackgroundColor=white;
        if isempty(summary)
            titles={'Input'};pages={{'!Edit the inputs, then press Solve.'}};
            if ~isempty(message),pages={{'#Check input',['!' message]}};end
        elseif view==1
            page.BackgroundColor=pale;
            titles={'Transfer function'};
            pages={[{'#Overall transfer function'} summary.resultLines summary.preview]};
        elseif view==4
            count=1;
            if isempty(summary.sign),count=ceil(numel(summary.stages)/3);end
            titles=cell(1,count);
            for j=1:count,titles{j}=sprintf('Path %d to %d',3*j-2,min(3*j,numel(summary.stages)));end
        else
            if view==2
                [titles,pages]=lt5pages(summary.steps,1);
            else
                [titles,pages]=lt5pages(summary.checks,1);
            end
        end
        N=numel(titles);section=max(1,min(number,N));
        if N>1
            nav.Visible='on';out.RowHeight={34,36,32,'1x'};
            labels=cell(1,N);
            for j=1:N,labels{j}=sprintf('%d/%d    %s',j,N,titles{j});end
            picker.ItemsData=[];picker.Items=labels;picker.ItemsData=1:N;picker.Value=section;
            picker.Tooltip=titles{section};
            prev.Enable=section>1;next.Enable=section<N;
        else
            nav.Visible='off';out.RowHeight={34,36,0,'1x'};
        end
        drawnow
        if ~isvalid(win),return;end
        widthUsed=win.Position(3);heightUsed=win.Position(4);
        if narrow && showForm,busy=false;return;end
        % InnerPosition can still refer to the previous frame during a
        % resize callback. Use the actual window and grid allocation.
        areaWidth=widthUsed-layout.ColumnWidth{1}-sum(out.Padding([1 3]));
        try
            if view==4
                grid=uigridlayout(page,[1 1],'Padding',[3 4 3 4],'BackgroundColor',white);
                ax=uiaxes(grid);lt5diagram(ax,summary,section,fs/14)
            else
                lt5paint(page,pages{section},fs,ink,teal,cache,areaWidth);
            end
        catch err
            if ~isvalid(win),return;end
            delete(page.Children);
            lt5paint(page,{'#Display unavailable',['!' err.message]},fs,ink,red,cache,areaWidth)
        end
        busy=false;
        if isvalid(win) && ~isempty(summary) && (~narrow || ~showForm) && ...
                (abs(win.Position(3)-widthUsed)>2 || abs(win.Position(4)-heightUsed)>2)
            resize([],[])
        end
    end
end

function [titles,pages]=lt5pages(L,group)
% Keep related steps together, with headings repeated inside the page.
beg=find(startsWith(L,'#'));beg=beg(:).';
if isempty(beg) || beg(1)~=1,beg=[1 beg];end
beg=[beg(1:group:end),numel(L)+1];
titles=cell(1,numel(beg)-1);pages=titles;
for j=1:numel(titles)
    pages{j}=L(beg(j):beg(j+1)-1);
    title=regexprep(L{beg(j)},'^#\d*\s*','');
    titles{j}=title;
end
end

function lt5paint(parent,lines,fs,ink,accent,cache,areaWidth)
% Measure each rendered formula in a separate intrinsic-width column.
% A nested fraction therefore takes both its true height and true width.
% Widths are cached by font size and formula, never by the screen size.
lines=cellfun(@strtrim,lines(:).','UniformOutput',false);
margin=64;mathSize=fs+3;
width=max(110,areaWidth-margin);
id=0;
for pass=1:18
    widths=lt5measure(parent,lines,mathSize,cache);
    big=find(widths>width);
    if isempty(big),break;end
    for j=fliplr(big(:).')
        z=lines{j};
        [pair,id]=lt5break(z,id);
        if pass==18 || isempty(pair)
            % An indivisible, excessively long numeral or unsupported token.
            % Retain all characters and explicitly label the exact source.
            pair={'!Exact LaTeX for an indivisible expression',['!' z]};
        end
        lines=[lines(1:j-1) pair lines(j+1:end)];
    end
end
g=uigridlayout(parent,[numel(lines) 1],'ColumnWidth',{'1x'},...
    'RowHeight',repmat({'fit'},1,numel(lines)),'Padding',[15 16 24 16],...
    'BackgroundColor',parent.BackgroundColor,'Scrollable','on','RowSpacing',11);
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
end

function widths=lt5measure(parent,lines,sz,cache)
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
        else
            cache(group{j})=numel(group{j})*sz;
        end
    end
    clear cleanup
end
for j=1:numel(ids),widths(ids(j))=cache(keys{j});end
end

function [pair,id]=lt5break(z,id)
% Only break outside braces, exponents, function arguments and brackets.
% Inside a large fraction or grouped product define an auxiliary quantity
% instead of cutting through a denominator or stretching a delimiter.
pair={};idx=lt5cuts(z);n=numel(z);
if ~isempty(idx)
    [~,i]=min(abs(idx-(n+1)/2));
    k=idx(i);
    a=strtrim(z(1:k-1));b=strtrim(z(k:end));
    if endsWith(a,'\quad') || endsWith(a,'\qquad')
        a=regexprep(a,'\\q?quad$','');
    end
    if startsWith(b,'\,')
        b=['\cdot ' b(3:end)];
    elseif startsWith(b,',')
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
        if b-a>max(9,amount) && ~isempty(lt5cuts(z(a+1:b)))
            amount=b-a;best=[a b];
        end
    end
end
if ~isempty(best)
    id=id+1;name=['D_{' num2str(id) '}'];a=best(1);b=best(2);
    if ~isempty(regexp(z(a+1:b),'(?<![a-z\\])t(?![a-z])','once'))
        name=[name '(t)'];
    elseif ~isempty(regexp(z(a+1:b),'(?<![a-z\\])s(?![a-z])','once'))
        name=[name '(s)'];
    end
    pair={[z(1:a) name z(b+1:end)],[name '=' z(a+1:b)]};
end
end

function idx=lt5cuts(z)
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
        elseif c=='\' && startsWith(z(k:end),'\,') && k>3 && k<numel(z)-3
            idx(end+1)=k; %#ok<AGROW>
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

