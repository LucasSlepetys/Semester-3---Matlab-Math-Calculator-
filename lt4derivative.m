function [answer,steps,info]=lt4derivative(pieces,eq,initial,weights,candidate)
%LT4DERIVATIVE  Generalized derivative or response to p*u + q*Du.
% Run without inputs. Requires Symbolic Math Toolbox, lt3impulse.m for
% checks and lt3ode.m for ODE mode. All calculations run locally.
%
% [D,steps,r] = lt4derivative({0,'2+t'; 1,3; 4,0})
% [D,steps,r] = lt4derivative({0,5},[],[],[],'5*delta(t)')
% [x,steps,r] = lt4derivative({0,'exp(-3*t)'},"x''+5*x'+4*x=f(t)",[1 0],[2 -1])
% [x,steps,r] = lt4derivative({0,0; 2,1},[0 1 4],0,[0 2],'2*H(t-2)*exp(-4*(t-2))')
%
% Rows contain start time and a smooth formula in absolute t, starting at
% zero. The initial signal is zero before t=0. Specify exact numbers as
% strings. No time-dependent denominators or hidden switches in a piece.
% ODE: use a linear left side or [a b c] for a*x''+b*x'+c*x = p*u+q*Du.
% Supply [x(0-) x'(0-)] or x(0-) for first order, then [p q].
% Optional candidate is the complete time-domain result. Use H and delta.
% Results: r.ordinary, r.jumps, r.D, r.U, r.DU, r.X, r.ode.branches,
% r.verified (internal check), r.comparison (your answer), r.checks.
% At switches use the one-sided limits, not MATLAB's H(0) convention.
% See LT4 pp. 5-11, 14-21 and 24-31. Teacher's formula table pp. 2-5.
if nargin==0
    openLT4()
    return
end
if nargin<2,eq=[];end
if nargin<3,initial=[];end
if nargin<4,weights=[];end
if nargin<5,candidate=[];end
[answer,steps,info]=lt4core(pieces,eq,initial,weights,candidate);
end

function openLT4()
ink=[.079 .15 .24];muted=[.28 .36 .43];teal=[.005 .39 .36];
white=[1 1 1];gray=[.935 .955 .97];pale=[.89 .965 .945];red=[.69 .18 .08];
screen=get(groot,'ScreenSize');
w=min(1360,screen(3)-70);h=min(800,screen(4)-115);
win=uifigure('Name','LT4    |    Generalized derivatives','Tag','SDU_LT4',...
    'AutoResizeChildren','off','Color',white,'Visible','off','Position',[40 55 w h]);
movegui(win,'center')
layout=uigridlayout(win,[1 2],'Padding',[0 0 0 0],'ColumnSpacing',0,...
    'ColumnWidth',{340,'1x'},'BackgroundColor',white);
form=uigridlayout(layout,[3 1],'Padding',[14 12 14 12],...
    'RowHeight',{35,'1x',40},'RowSpacing',9,'BackgroundColor',gray);
bar=uigridlayout(form,[1 2],'Padding',[0 0 0 0],'ColumnWidth',{'1x',74},...
    'ColumnSpacing',8,'BackgroundColor',gray);
mode=uidropdown(bar,'Items',{'Generalized derivative','ODE with Du'},'FontSize',14,...
    'BackgroundColor',white,'FontColor',ink,'Tag','mode','ValueChangedFcn',@switchMode);
btn(bar,'Demo',@demo,white,teal,'demo');
fields=uigridlayout(form,[9 1],'Padding',[0 0 14 0],'RowSpacing',5,...
    'Scrollable','on','BackgroundColor',gray);
heading=note(fields,'LT4    /    Input signal  u(t)',16,ink,true);
note(fields,'One row per piece. Enter start, formula in t. Start at 0. Use * for products and exp(-t) for decay.',13,muted,false);
pieces=area(fields,'pieces');
pieces.Tooltip='Zero before t = 0. Enter a zero row for a delay. Use numerical constants, pi and exact fractions. The last row continues.';
note(fields,'Time in consistent units. Zero before t = 0.',13,muted,false);
sys=uigridlayout(fields,[6 4],'Padding',[0 0 0 0],'ColumnWidth',{'1x','1x','1x','1x'},...
    'RowHeight',{21,34,21,32,21,32},'RowSpacing',4,'ColumnSpacing',8,'BackgroundColor',gray);
span(note(sys,'Equation with f(t) on the right',13,ink,true),1,1:4);
eq=box(sys,'equation','');span(eq,2,1:4);
eq.Tooltip='First or second order. For example, x'''' + x = f(t). Constant coefficients only.';
span(note(sys,'x(0-)   before',13,ink,true),3,1:2);
span(note(sys,'x''(0-)   order 2',13,ink,true),3,3:4);
x0=box(sys,'x0','');span(x0,4,1:2);v0=box(sys,'v0','');span(v0,4,3:4);
v0.Tooltip='Leave blank for a first-order equation.';
span(note(sys,'f(t) = p u(t) + q Du(t)',14,ink,true),5,1:4);
span(note(sys,'p',14,teal,true),6,1);
p=box(sys,'p','');span(p,6,2);
span(note(sys,'q',14,teal,true),6,3);
q=box(sys,'q','');span(q,6,4);
candidateLabel=note(fields,'Check my Du(t)   /   optional',14,ink,true);
candidate=area(fields,'candidate');
note(fields,'One expression. Use H(t-2), delta(t-2) and explicit products. Leave blank to skip.',13,muted,false);
note(fields,'Use smooth pieces. Put every switch on its own row. The solver supplies H and delta.',13,muted,false);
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
names={'Answer','Working','Checks','Graphs'};tab=cell(1,4);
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
demo([],[])

    function h=note(parent,str,sz,col,bold)
        h=uilabel(parent,'Text',str,'FontSize',sz,'FontColor',col,'WordWrap','on','Interpreter','none');
        if bold,h.FontWeight='bold';end
    end
    function h=btn(parent,str,cb,bg,col,tag)
        h=uibutton(parent,'Text',str,'ButtonPushedFcn',cb,'FontWeight','bold',...
            'FontSize',13,'FontColor',col,'BackgroundColor',bg,'Tag',tag);
    end
    function h=box(parent,tag,val)
        h=uieditfield(parent,'text','Value',val,'FontSize',15,'FontName','Consolas',...
            'FontColor',ink,'BackgroundColor',white,'Tag',tag,'ValueChangedFcn',@dirty);
    end
    function h=area(parent,tag)
        h=uitextarea(parent,'FontName','Consolas','FontSize',15,'FontColor',ink,...
            'BackgroundColor',white,'Tag',tag,'WordWrap','on','ValueChangedFcn',@dirty);
    end
    function span(h,r,cols)
        h.Layout.Row=r;h.Layout.Column=unique(cols([1 end]));
    end
    function flag=isODE()
        flag=strcmp(mode.Value,mode.Items{2});
    end
    function switchMode(~,~)
        if isODE()
            sys.Visible='on';heading.Text='LT4    /    System input  u(t)';
            candidateLabel.Text='Check my x(t)   /   optional';
            fields.RowHeight={'fit','fit',86,'fit',185,'fit',60,'fit','fit'};
        else
            sys.Visible='off';heading.Text='LT4    /    Input signal  u(t)';
            candidateLabel.Text='Check my Du(t)   /   optional';
            fields.RowHeight={'fit','fit',150,'fit',0,'fit',75,'fit','fit'};
        end
        dirty([],[])
    end
    function dirty(~,~)
        if busy,return;end
        summary=[];message='';state.Text='Edited    /    press Solve';state.FontColor=muted;
        show(1,1)
    end
    function demo(~,~)
        if busy,return;end
        eq.Value='x'''' + 5*x'' + 4*x = f(t)';x0.Value='1';v0.Value='0';p.Value='2';q.Value='-1';
        if isODE()
            pieces.Value={'0, exp(-3*t)'};
        else
            pieces.Value={'0, 2+t';'1, 3';'4, 0'};
        end
        candidate.Value={''};
        switchMode([],[])
        scroll(fields,'top')
        solve([],[])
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
        if ~busy && (~narrow || ~showForm) && ~isempty(summary)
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
            rows=cellstr(string(pieces.Value));data=cell(0,2);
            for j=1:numel(rows)
                z=strtrim(rows{j}); if isempty(z),continue;end
                pair=strsplit(z,',','CollapseDelimiters',false);
                if numel(pair)~=2,error('Line %d needs a start time, a comma and one expression in t. For example, enter 0, 2*t.',j);end
                data(end+1,:)=pair; %#ok<AGROW>
            end
            e=[];ic=[];pq=[];
            if isODE()
                e=eq.Value;ic={x0.Value,v0.Value};pq={p.Value,q.Value};
                if isempty(strtrim(e)),error('Enter a linear equation with f(t) on the right.');end
            end
            own=strjoin(cellstr(string(candidate.Value)),' ');
            [~,~,s]=lt4core(data,e,ic,pq,own);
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
            titles={'Input'};pages={{'!Edit the signal, then press Solve.'}};
            if ~isempty(message),pages={{'#Check input',['!' message]}};end
        elseif view==1
            page.BackgroundColor=pale;
            if isempty(summary.ode)
                title='Generalized derivative';
                details='!g is the ordinary derivative on each open interval. J lists the impulses by signed area.';
            else
                title='System response';
                details='!Read each interval from the right. Working shows the full forcing, transforms and inverse.';
            end
            titles={title};
            result=[{['#' title]} summary.resultLines];
            % Keep the parsed question in sight even with many branches.
            if numel(summary.resultLines)>3
                pages=[summary.preview result {details}];
            else
                pages=[result summary.preview {details}];
            end
            pages={pages};
        elseif view==4
            titles={'Signal and slope','Impulse areas'};
            if ~isempty(summary.ode),titles=[titles {'Forcing','Response'}];end
        else
            if view==2
                [titles,pages]=lt4pages(summary.steps,2);
            else
                [titles,pages]=lt4pages(summary.checks,1);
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
                lt4plot(page,summary,section,fs)
            else
                lt4paint(page,pages{section},fs,ink,teal,cache,areaWidth);
            end
        catch err
            if ~isvalid(win),return;end
            delete(page.Children);
            lt4paint(page,{'#Display unavailable',['!' err.message]},fs,ink,red,cache,areaWidth)
        end
        busy=false;
        if isvalid(win) && ~isempty(summary) && (~narrow || ~showForm) && ...
                (abs(win.Position(3)-widthUsed)>2 || abs(win.Position(4)-heightUsed)>2)
            resize([],[])
        end
    end
end

function [titles,pages]=lt4pages(L,group)
% Keep related steps together, with headings repeated inside the page.
beg=find(startsWith(L,'#'));beg=beg(:).';
if isempty(beg) || beg(1)~=1,beg=[1 beg];end
beg=[beg(1:group:end),numel(L)+1];
titles=cell(1,numel(beg)-1);pages=titles;
for j=1:numel(titles)
    pages{j}=L(beg(j):beg(j+1)-1);
    title=regexprep(L{beg(j)},'^#\d*\s*','');
    if startsWith(title,'Differentiate'),title='Slopes and jumps';
    elseif startsWith(title,'Combine'),title='Full derivative';
    elseif startsWith(title,'Separate the ordinary'),title='Forcing';
    elseif startsWith(title,'Transform the equation'),title='Solve for X(s)';
    elseif startsWith(title,'Check using'),title='Derivative rule';
    elseif startsWith(title,'Check the transformed'),title='Forcing';
    elseif startsWith(title,'Check   /'),title='Motion and jumps';
    elseif startsWith(title,'Your answer'),title='Your answer';
    elseif contains(title,'Partial fractions'),title='Partial fractions';
    elseif contains(title,'Inverse transform'),title='Inverse transform';
    elseif contains(title,'second shift'),title='Shift in time';
    elseif contains(title,'Read off'),title='Intervals';
    else,title=['Step ' num2str(j)];
    end
    titles{j}=title;
end
end

function lt4paint(parent,lines,fs,ink,accent,cache,areaWidth)
% Measure each rendered formula in a separate intrinsic-width column.
% A nested fraction therefore takes both its true height and true width.
% Widths are cached by font size and formula, never by the screen size.
lines=cellfun(@strtrim,lines(:).','UniformOutput',false);
margin=64;mathSize=fs+3;
width=max(110,areaWidth-margin);
id=0;
for pass=1:18
    widths=lt4measure(parent,lines,mathSize,cache);
    big=find(widths>width);
    if isempty(big),break;end
    for j=fliplr(big(:).')
        z=lines{j};
        [pair,id]=lt4break(z,id);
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

function widths=lt4measure(parent,lines,sz,cache)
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

function [pair,id]=lt4break(z,id)
% Only break outside braces, exponents, function arguments and brackets.
% Inside a large fraction or grouped product define an auxiliary quantity
% instead of cutting through a denominator or stretching a delimiter.
pair={};idx=lt4cuts(z);n=numel(z);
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
        if b-a>max(9,amount) && ~isempty(lt4cuts(z(a+1:b)))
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

function idx=lt4cuts(z)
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

function lt4plot(parent,info,page,fs)
% An impulse is a signed area. Keep it on its own axis. Plot each time
% interval separately so discontinuities are never joined by sloping lines.
ink=[.085 .16 .25];teal=[.015 .41 .38];blue=[.13 .34 .65];
rust=[.71 .25 .09];gray=[.46 .54 .61];white=[1 1 1];
t=sym('t');d=reshape(double(info.starts),1,[]);
if any(~isfinite(d)) || any(diff(d)<=0)
    error('The switch times cannot be distinguished at plotting precision.')
end
if isscalar(d)
    last=5;
else
    last=d(end)+max(.32*d(end),median(diff(d)));
end
ends=[d(2:end),last];
lims=[-.10*last,1.055*last];
points=round(.75*fs);
if page>2 && isempty(info.ode),error('Choose an equation to plot the system response.');end
rows=1+double(page==1 || page==3 || (page==4 && info.ode.order==2));
g=uigridlayout(parent,[rows 1],'Padding',[6 8 8 6], ...
    'RowSpacing',10,'BackgroundColor',white);
switch page
    case 1
        curve(1,info.pieces,'Input signal','u(t)',teal,true,false)
        curve(2,info.ordinary,'Ordinary derivative','g(t)',blue,true,true)
    case 2
        impulses(1,info.jumps,'Du','Area  d_i')
    case 3
        curve(1,info.ode.inputs,'Ordinary forcing','f_i(t)',teal,true,true)
        impulses(2,info.ode.areas,'f','Area  A_i')
    case 4
        curve(1,info.ode.branches,'Response','x(t)',teal,false,false)
        if rows==2
            curve(2,diff(info.ode.branches,t),'Rate of change','dx/dt',blue,false,false)
        end
    otherwise
        error('Choose a signal, impulse, forcing or response plot.')
end

    function ax=axisFor(row,caption,unit)
        ax=uiaxes(g,'Color',white,'XColor',ink,'YColor',ink,'GridColor',ink, ...
            'GridAlpha',.115,'FontSize',points,'Box','off');
        ax.Layout.Row=row;ax.Layout.Column=1;
        ax.Toolbar.Visible='off';hold(ax,'on');grid(ax,'on');
        title(ax,caption,'FontSize',points+1,'Color',ink,'Interpreter','none')
        ylabel(ax,unit,'FontSize',points,'Color',ink)
        if row==rows,xlabel(ax,'Time  t','Color',ink,'FontSize',points);end
        xlim(ax,lims)
        yline(ax,0,'Color',gray,'LineWidth',.8);
    end
    function setRange(ax,lo,hi,pad)
        span=hi-lo;
        if span==0,span=1;end
        ylim(ax,[lo-pad*span hi+pad*span])
    end
    function curve(row,branch,caption,unit,color,causal,openStart)
        ax=axisFor(row,caption,unit);
        lo=0;hi=0;
        if causal
            plot(ax,[lims(1) 0],[0 0],'LineWidth',1.8,'Color',color)
            plot(ax,0,0,'o','MarkerSize',5,'Color',color,'MarkerFaceColor',white)
        end
        for k=1:numel(d)
            fn=matlabFunction(branch(k),'Vars',t);
            times=linspace(d(k),ends(k),500);
            y=double(fn(times))+zeros(size(times));
            if any(~isfinite(y)) || any(abs(imag(y))>1e-9*(1+abs(real(y))))
                error('A branch is outside the real plotting range. Use the exact interval results.')
            end
            y=real(y);
            lo=min(lo,min(y));hi=max(hi,max(y));
            if numel(d)<=18,xline(ax,d(k),'--','Color',gray,'LineWidth',.7);end
            plot(ax,times,y,'Color',color,'LineWidth',1.9);
            if k<numel(d)
                plot(ax,times(end),y(end),'o','MarkerSize',5,'Color',color,'MarkerFaceColor',white)
            end
            if openStart,face=white;else,face=color;end
            plot(ax,times(1),y(1),'o','MarkerSize',5,'Color',color,'MarkerFaceColor',face);
        end
        setRange(ax,lo,hi,.16)
    end
    function impulses(row,weights,name,unit)
        a=reshape(double(weights),1,[]);
        if ~isreal(a) || any(~isfinite(a))
            error('Impulse areas exceed the real plotting range. Use the exact signed areas.')
        end
        use=a~=0;
        if any(use)
            caption=[name '   /   Signed impulse areas'];
        else
            caption=[name '   /   No impulses'];
        end
        ax=axisFor(row,caption,unit);
        if any(use)
            stem(ax,d(use),a(use),'filled','Color',rust,'MarkerSize',5, ...
                'LineWidth',1.9,'ShowBaseLine','off')
        end
        setRange(ax,min([a 0]),max([a 0]),.21)
    end
end

function [answer,steps,info]=lt4core(pieces,eq,initial,weights,candidate)
% Each row continues until the next start. At a switch the entire left
% formula is subtracted. H(0) is never used to measure a one-sided limit.
if nargin<2,eq=[];end
if nargin<3,initial=[];end
if nargin<4,weights=[];end
if nargin<5,candidate=[];end
system=~l4empty(eq);
if ~iscell(pieces),pieces=num2cell(pieces);end
if isempty(pieces) || ~ismatrix(pieces) || size(pieces,2)~=2
    error('Use two columns, start time and formula in t. Start at zero.')
end
pieces(all(cellfun(@l4empty,pieces),2),:)=[];
n=size(pieces,1);
if n==0,error('Enter at least one piece starting at zero.');end
if system
    if isempty(which('lt3ode')),error('Put lt3ode.m in this folder to solve the equation.');end
    if ~iscell(weights),weights=num2cell(weights);end
    if numel(weights)~=2,error('Provide both p and q for p*u + q*Du.');end
    p=l4expr(weights{1},'coefficient p',0);q=l4expr(weights{2},'coefficient q',0);
    weights=[p q];
end
t=sym('t');s=sym('s');a=sym(zeros(1,n));
u=a;g=a;j=a;left=a;right=a;
for k=1:n
    a(k)=l4expr(pieces{k,1},sprintf('start in row %d',k),0);
    if k==1
        if ~l4zero(a(k)),error('Start at t = 0. For a delay, make the first formula zero.');end
    elseif ~isAlways(a(k)>a(k-1),'Unknown','false')
        error('Times must increase strictly. Check row %d.',k)
    end
    u(k)=l4expr(pieces{k,2},sprintf('formula in row %d',k),1);
    g(k)=diff(u(k),t);
    if k>1,left(k)=subs(u(k-1),t,a(k));end
    right(k)=subs(u(k),t,a(k));
    if ~l4finite([left(k) right(k)])
        error('Both one-sided limits must be finite and real at the start of row %d.',k)
    end
    j(k)=simplify(right(k)-left(k));
end
du=[u(1) u(2:end)-u(1:end-1)];dg=[g(1) g(2:end)-g(1:end-1)];
input=sym(0);reg=sym(0);imp=sym(0);
for k=1:n
    input=input+du(k)*heaviside(t-a(k));
    reg=reg+dg(k)*heaviside(t-a(k));
    imp=imp+j(k)*dirac(t-a(k));
end
D=reg+imp;
steps={'#Differentiate inside each interval', ...
    '!The signal is zero before t = 0. Each formula is in the original time t. The last row continues indefinitely.', ...
    'D u=g+\sum_i d_i\delta(t-a_i),\qquad g(t)=u_i^\prime(t)'};
for k=1:n
    steps{end+1}=[l4bounds(a,k,false) ',\quad u_i(t)=' l4tex(u(k))]; %#ok<AGROW>
    steps{end+1}=['g(t)=\frac{d}{dt}\left(' l4tex(u(k)) '\right)=' l4tex(g(k))]; %#ok<AGROW>
end
steps=[steps {'#Measure the jumps', ...
    'd_i=u(a_i^+)-u(a_i^-),\qquad u(0^-)=0', ...
    '!A zero jump contributes no impulse. The coefficient is a signed area.'}];
for k=1:n
    steps{end+1}=['a_{' num2str(k) '}=' l4tex(a(k)) ',\quad d_{' num2str(k) '}=' ...
        l4paren(right(k)) '-\left(' l4tex(left(k)) '\right)=' l4tex(j(k))]; %#ok<AGROW>
end
res={'Du(t)=g(t)+J(t)',['J(t)=' l4tex(imp)]};
for k=1:n
    res{end+1}=['g(t)=' l4tex(g(k)) ',\qquad ' l4bounds(a,k,false)]; %#ok<AGROW>
end
steps=[steps {'#Combine the ordinary part and the impulse part', ...
    'D[v(t)H(t-a)]=v^\prime(t)H(t-a)+v(a)\delta(t-a)', ...
    '!Here v is smooth through the switch. Evaluate the multiplier of the impulse at that switch.', ...
    ['u(t)=' l4tex(input)],['g(t)=' l4tex(reg)],['J(t)=' l4tex(imp)],['Du(t)=' l4tex(D)]}];
[U,DU,ok,checks]=l4transform(a,du,D,t,s);
ode=[];X=[];force=[];answer=D;
if system
    f=simplify(p*u+q*g);A=simplify(q*j);
    force=p*input+q*D;
    events=cell(n,3);
    steps=[steps {'#Form the forcing term', ...
        'f(t)=p\,u(t)+q\,Du(t)', ...
        ['p=' l4tex(p) ',\qquad q=' l4tex(q)], ...
        'f_i=p\,u_i+q\,g_i,\qquad A_i=q\,d_i'}];
    for k=1:n
        events(k,:)={a(k),f(k),A(k)};
        ii=['_{' num2str(k) '}'];
        steps{end+1}=['f' ii '(t)=' l4paren(p) '\left(' l4tex(u(k)) '\right)+' ...
            l4paren(q) '\left(' l4tex(g(k)) '\right)=' l4tex(f(k))]; %#ok<AGROW>
        steps{end+1}=['A' ii '=' l4paren(q) '\left(' l4tex(j(k)) '\right)=' l4tex(A(k))]; %#ok<AGROW>
    end
    steps{end+1}='!Use pre-switch initial values at 0 minus. The forcing includes the full impulse at zero exactly once.';
    [answer,work,ode]=lt3ode(eq,initial,events);
    X=ode.X;ok=ok && ode.verified;
    steps=[steps work(1:end-numel(ode.checks))];
    if ~isempty(U)
        residual=simplify(ode.F-(p+q*s)*U);
        ok=ok && l4zero(residual);
        checks=[checks {'#Check the transformed forcing', ...
            'F(s)=(p+q s)U(s)', ...
            ['F(s)-\left(' l4tex(p+q*s) '\right)U(s)=' l4tex(residual)]}];
    end
    checks=[checks ode.checks];
    res=cell(1,n);
    for k=1:n
        branch=ode.branches(k);
        if n==1,branch=answer;end
        res{k}=['x(t)=' l4tex(branch) ',\qquad ' l4bounds(a,k,true)];
    end
end
comparison='Unchecked';
if ~l4empty(candidate)
    if system,values=ode.branches;areas=sym(zeros(1,n));else,values=g;areas=j;end
    [comparison,why,mine]=l4compare(candidate,a,values,areas,t);
    checks=[{['#Your answer   /   ' comparison],['!' why]} checks];
end
info=struct('starts',a,'pieces',u,'ordinary',g,'jumps',j,'D',D, ...
    'input',input,'force',force,'weights',weights,'ode',ode,'X',X, ...
    'U',U,'DU',DU,'verified',ok,'comparison',comparison);
% Use the actual parsed pieces and the same jump convention as the ODE.
read={'#What MATLAB read'};
if system
    rhs=l4rhs(weights);
    read=[read {[ode.lhsTex ' = f(t) = ' rhs],...
        [ode.icTex ',\qquad p=' l4tex(p) ',\quad q=' l4tex(q)]}];
    signals={['u(t)=' l4tex(input)],['\frac{du}{dt}=Du(t)=' l4tex(D)],...
        ['f(t)=' l4tex(expand(force,'ArithmeticOnly',true))]};
    if n<=3,read=[read signals];end
    read{end+1}='#Input intervals';
end
read{end+1}='u(t)=0,\qquad t<0';
for k=1:n
    read{end+1}=['u(t)=' l4tex(u(k)) ',\qquad ' l4bounds(a,k,true)]; %#ok<AGROW>
end
if system && n>3
    read=[read {'#Signal, derivative and forcing'} signals];
end
if ~l4empty(candidate)
    if system,label='x(t)';else,label='Du(t)';end
    read=[read {'#Your entry for comparison',[label '=' l4tex(mine)]}];
end
info.preview=read;
info.resultLines=res;info.steps=steps;info.checks=checks;
steps=[steps checks];
end

function rhs=l4rhs(weights)
% Retain the two named signals, even when their evaluated terms cancel.
rhs='';names={'u(t)','\frac{du}{dt}'};
for k=1:2
    v=weights(k);
    if l4zero(v),continue;end
    if isAlways(v<0,'Unknown','false')
        rhs=[rhs ' - '];v=-v; %#ok<AGROW>
    elseif ~isempty(rhs)
        rhs=[rhs ' + ']; %#ok<AGROW>
    end
    if ~l4zero(v-1),rhs=[rhs l4paren(v) '\,'];end %#ok<AGROW>
    rhs=[rhs names{k}]; %#ok<AGROW>
end
if isempty(rhs),rhs='0';end
end

function [U,DU,ok,L]=l4transform(a,du,D,t,s)
DU=[];ok=false;
L={'#Check using the derivative theorem', ...
    '\mathcal L\{Du\}=sU(s)-u(0^-)=sU(s)', ...
    '!The ordinary derivative alone omits impulses. For the full derivative, the initial value is taken before the switch.'};
try
    U=sym(0);
    for k=1:numel(a)
        v=laplace(subs(du(k),t,t+a(k)),t,s);
        if has(v,t) || hasSymType(v,'laplace'),error('Unavailable transform.');end
        U=U+exp(-s*a(k))*v;
    end
    U=simplify(U);
    if isempty(which('lt3impulse'))
        L{end+1}='!Add lt3impulse.m to run the independent impulse transform check.';
        return
    end
    DU=lt3impulse('forward',D);
    r=simplify(DU-s*U);ok=l4zero(r);
    L=[L {['U(s)=' l4tex(U)],['\mathcal L\{Du\}=' l4tex(DU)], ...
        ['\mathcal L\{Du\}-sU(s)=' l4tex(r)]}];
    if ok
        L{end+1}='!Verified. Transforming the slopes and signed impulses gives the same result as transforming the original signal and multiplying by s.';
    else
        L{end+1}='!Inconclusive. MATLAB could not verify the transform identity.';
    end
catch
    U=[];DU=[];ok=false;
    L{end+1}='!Inconclusive. The independent Laplace check is unavailable for this expression.';
end
end

function [status,why,v]=l4compare(candidate,a,g,j,t)
% Compare as distributions on t >= 0. Check every impulse, then every
% open interval. A numerical sample never establishes equivalence.
status='Inconclusive';
why='Try a sum of ordinary terms, H(t-a) and delta(t-a) with explicit products.';
v=l4expr(candidate,'answer',2);
if isempty(which('lt3impulse'))
    why='Put lt3impulse.m in this folder to compare your answer.';return
end
try
    [~,~,m]=lt3impulse('forward',v);
    unknown=false;
    for z=[a(:).' reshape(m.delays,1,[])]
        err=sym(0);
        for k=1:numel(a)
            if l4zero(z-a(k)),err=err-j(k);end
        end
        for k=1:numel(m.delays)
            if l4zero(z-m.delays(k)),err=err+m.areas(k);end
        end
        if l4nonzero(err)
            status='Incorrect';why=['Check the signed impulse area at t = ' char(z) '.'];return
        elseif ~l4zero(err)
            unknown=true;
        end
    end
    points=[a(:).' m.cuts(:).'];
    [~,ix]=sort(double(points));points=points(ix);
    H=findSymType(m.regular,'heaviside');
    for k=1:numel(points)
        start=points(k);
        if k<numel(points)
            next=points(k+1);
            if l4zero(next-start),continue;end
            if ~isAlways(next>start,'Unknown','false'),return;end
        else
            next=start+2;
        end
        test=(start+next)/2;
        idx=find(isAlways(a<=start,'Unknown','false'),1,'last');
        actual=m.regular;
        for r=1:numel(H)
            actual=subs(actual,H(r),subs(H(r),t,test));
        end
        err=simplify(actual-g(idx));
        if l4zero(err),continue;end
        if l4nonzero(subs(err,t,test)) || l4nonzero(subs(err,t,(2*start+next)/3)) || ...
                l4nonzero(subs(err,t,(start+2*next)/3))
            status='Incorrect';why=['The ordinary expressions differ on the interval starting at t = ' char(start) '.'];return
        end
        unknown=true;
    end
    if unknown
        why='No mismatch was proved, but MATLAB could not verify every identity.';
    else
        status='Correct';why='All open intervals and signed impulse areas agree. Single point values of H do not affect this check.';
    end
catch
    % Unsupported products or unproved transforms cannot certify an answer.
end
end

function v=l4expr(x,name,mode)
if l4empty(x),error('Enter the %s.',name);end
if isnumeric(x) || isa(x,'sym')
    if ~isscalar(x),error('Enter one expression for the %s.',name);end
    x=char(sym(x));
end
if ~(ischar(x) && isrow(x)) && ~(isstring(x) && isscalar(x))
    error('Use a single expression for the %s.',name)
end
raw=lower(strtrim(char(x)));
raw=strrep(strrep(strrep(raw,char(8722),'-'),char(960),'pi'),char(948),'delta');
raw=regexprep(raw,'\.([*/^])','$1');
words={'pi','sqrt','sin','cos','exp','sinh','cosh'};
if mode>0,words=[words {'t'}];end
if mode==2
    raw=regexprep(raw,'\<delta\s*\(','dirac(');
    raw=regexprep(raw,'\<h\s*\(','heaviside(');
    words=[words {'dirac','heaviside'}];
end
if ~isempty(regexp(raw,'[^a-z0-9.\s+*/^()-]','once')) || ...
        ~all(ismember(regexp(raw,'[a-z]+','match'),words))
    error('Check the %s. Use * for products, exp(-t), sin(t), cos(t) and numeric constants. Put switches in separate rows.',name)
end
try
    v=str2sym(raw);
catch
    error('Check the %s. Use * for products and parentheses for grouping.',name)
end
t=sym('t');var=symvar(v);
if ~isscalar(v) || (~isempty(var) && (~mode || ~isequal(var,t)))
    error('Use only numerical constants and, in a time formula, the variable t for the %s.',name)
end
if isempty(var)
    if ~l4finite(v),error('Enter a finite real value for the %s.',name);end
    return
end
% Support everywhere smooth branches, without hidden poles or branch cuts.
powers=findSymType(v,'power');
for k=1:numel(powers)
    z=children(powers(k));
    if has(powers(k),t) && (has(z{2},t) || ~isAlways(z{2}>=0,'Unknown','false') || ~l4zero(z{2}-floor(z{2})))
        error('Use nonnegative integer powers of time expressions in the %s. For decay use exp(-t).',name)
    end
end
if mode==1 && (~l4finite(subs(v,t,0)) || ~l4finite(subs(v,t,1)) || contains(char(v),'1i'))
    error('The %s must be a smooth real expression in t.',name)
end
end

function tf=l4empty(x)
tf=isempty(x) || ((ischar(x) || isstring(x)) && isempty(strtrim(char(x))));
end

function tf=l4finite(x)
v=double(x);tf=isreal(v) && all(isfinite(v(:)));
end

function tf=l4zero(q)
tf=isequal(q,sym(0)) || isAlways(q==0,'Unknown','false');
end

function tf=l4nonzero(q)
tf=isAlways(q~=0,'Unknown','false');
end

function z=l4bounds(a,k,closed)
if closed,sign='\leq ';else,sign='<';end
z=[l4tex(a(k)) sign 't'];
if k<numel(a),z=[z '<' l4tex(a(k+1))];end
end

function z=l4paren(x)
z=l4tex(x);
if startsWith(z,'-') || isSymType(x,'plus'),z=['\left(' z '\right)'];end
end

function z=l4tex(x)
z=latex(x);
for name={'heaviside','dirac','e'}
    if strcmp(name{1},'heaviside'),rep='H';elseif strcmp(name{1},'dirac'),rep='\delta';else,rep='e';end
    z=strrep(z,['\mathrm{' name{1} '}'],rep);
    z=strrep(z,['\operatorname{' name{1} '}'],rep);
end
z=strrep(strrep(z,'heaviside','H'),'dirac','\delta');
end
