function Math3(subjectCode,startTool)
%MATH3  Run this file to open the Mathematics 3 calculator.
% Math3, Math3('LT'), Math3('FT'), Math3('VC') or Math3('General'). The optional second
% argument is a registered topic's function handle for direct entry.
% Use the subject, topic and task menus in that order. Drafts and text
% size belong to this window. All calculations run locally.
% For direct calls use help LaplaceTransform, help DifferentialEquations
% help SystemAnalysis, help FourierTransform, help DiscreteFourier or help Math3Algebra.
% See also help VectorFields. All four subjects use Symbolic Math Toolbox.
%
% Extend subjectCatalog below as topics become available. One topic
% module serves a family of calculations and provides:
%   f('@modes')                    -> cell array of visible task names
%   f('@form',index)              -> field and demo specification 
%   f('@solve',index,values)      -> report with answer, preview, working,
%                                    checks, graphs, plot and status
%   [a,steps,r] = f(mode,...)     -> calculation without a window
% Optional form fields: operatorTex (short equation), inputWarning(values)
% (nonblocking text only, also called while editing, no symbolic solving).
% A row starting with # is a heading, ! marks text, others are LaTeX.
% Keep the folder and dependencies together. No backup file is required.
if nargin<1,subjectCode='LT';end
if nargin<2,startTool=[];end
catalog=subjectCatalog();
codes={catalog.code};
entrySubject=find(strcmpi(codes,subjectCode),1);
if isempty(entrySubject),error('Math3:Subject','Choose LT, FT, VC or General.');end
lastTopic=ones(1,numel(catalog));
lastModes=cell(1,numel(catalog));
for k=1:numel(catalog)
    lastModes{k}=ones(1,numel(catalog(k).tools));
end
if ~isempty(startTool)
    if ~isa(startTool,'function_handle'),error('Math3:Tool','Choose a topic from the selected subject.');end
    selected=find(cellfun(@(x)isequal(x,startTool),catalog(entrySubject).tools),1);
    if isempty(selected),error('Math3:Tool','The selected subject does not include that topic.');end
    lastTopic(entrySubject)=selected;
end
solver=[];available=false;intro={};
ink=[.079 .15 .24];muted=[.28 .36 .43];teal=[.005 .39 .36];
white=[1 1 1];gray=[.935 .955 .97];pale=[.89 .965 .945];red=[.69 .18 .08];
screen=get(groot,'ScreenSize');
w=min(1360,screen(3)-70);h=min(800,screen(4)-115);
win=uifigure('Name','Mathematics 3','Tag','SDU_Laplace',...
    'AutoResizeChildren','off','Color',white,'Visible','off','Position',[40 55 w h]);
movegui(win,'center')
layout=uigridlayout(win,[1 2],'Padding',[0 0 0 0],'ColumnSpacing',0,...
    'ColumnWidth',{350,'1x'},'BackgroundColor',white);
form=uigridlayout(layout,[6 1],'Padding',[14 10 14 12],...
    'RowHeight',{20,34,33,34,'1x',40},'RowSpacing',6,'BackgroundColor',gray);
badge=note(form,'MATHEMATICS 3',13,teal,true);badge.Tag='lecture';
subject=uidropdown(form,'Items',{catalog.title},'ItemsData',1:numel(catalog),...
    'Value',entrySubject,'FontSize',15,'FontWeight','bold','BackgroundColor',teal,...
    'FontColor',white,'Tag','subject','ValueChangedFcn',@switchSubject,'Tooltip','Subject');
tool=uidropdown(form,'Items',{'Choose a topic'},'FontSize',14,'FontWeight','bold',...
    'BackgroundColor',white,'FontColor',ink,'Tooltip','Topic',...
    'Tag','tool','ValueChangedFcn',@switchTool);
bar=uigridlayout(form,[1 2],'Padding',[0 0 0 0],'ColumnWidth',{'1x',66},...
    'ColumnSpacing',7,'BackgroundColor',gray);
mode=uidropdown(bar,'Items',{'Choose task'},'FontSize',14,'BackgroundColor',white,...
    'FontColor',ink,'Tag','mode','ValueChangedFcn',@switchMode);
demoBtn=btn(bar,'Demo',@demo,white,teal,'demo');
holder=uipanel(form,'BorderType','none','BackgroundColor',gray);
actions=uigridlayout(form,[1 2],'Padding',[0 0 0 0],'ColumnSpacing',0,...
    'ColumnWidth',{0,'1x'},'BackgroundColor',gray);
previewBtn=btn(actions,'Preview',@solve,white,teal,'preview');
previewBtn.Visible='off';previewBtn.Tooltip='Read the expression as mathematics before calculating.';
go=btn(actions,'Solve',@solve,teal,white,'solve');go.FontSize=16;
out=uigridlayout(layout,[4 1],'Padding',[14 12 14 12],'RowSpacing',9,...
    'RowHeight',{34,36,32,'1x'},'BackgroundColor',white);
head=uigridlayout(out,[1 4],'Padding',[0 0 0 0],'ColumnSpacing',6,...
    'ColumnWidth',{'1x',126,84,54},'BackgroundColor',white);
state=note(head,'',15,teal,true);state.Tag='status';
copyResult=uidropdown(head,'Items',{'Copy result...'},'ItemsData',0,'Value',0,...
    'Tag','copyResult','FontSize',13,'FontColor',teal,'BackgroundColor',white,...
    'ValueChangedFcn',@copyExpression,'Enable','off',...
    'Tooltip','Choose an expression to copy. Paste it into the next task. Keep the original domain and ROC.');
copies=cell(0,2);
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
body=uigridlayout(out,[2 1],'Padding',[0 0 0 0],'RowSpacing',0,...
    'RowHeight',{0,'1x'},'ColumnWidth',{'1x'},'BackgroundColor',white);
notice=note(body,'',14,red,true);notice.Tag='inputWarning';notice.Visible='off';
notice.BackgroundColor=[1 .945 .93];
page=uipanel(body,'BorderType','none','BackgroundColor',white,'Tag','page');
summary=[]; view=1;section=1; fs=14; busy=false; narrow=false;
cache=containers.Map('KeyType','char','ValueType','double');
widthUsed=0;heightUsed=0;showForm=true;message=''; 
drafts=containers.Map('KeyType','char','ValueType','any');
% Cache solved reports only for this window. A draft can outlive its report.
reports=containers.Map('KeyType','char','ValueType','any');
key='';controls={};fields=[];spec=[];presets=[];
win.Visible='on';drawnow
win.SizeChangedFcn=@resize;
resize([],[])
switchSubject([],[])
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
    function switchSubject(~,~)
        if busy,return;end
        currentSubject=catalog(subject.Value);
        available=~isempty(currentSubject.tools);
        intro={};
        if available && currentSubject.symbolic && isempty(which('sym'))
            available=false;
            intro={'#Symbolic Math Toolbox required','!Choose a different subject or install the toolbox for this subject.'};
        end
        tool.Enable=available;mode.Enable=available;
        demoBtn.Enable=available;go.Enable=available;
        if ~available
            configureActions()
            if ~isempty(key),drafts(key)=readForm();end
            key='';solver=[];controls={};spec=[];presets=[];summary=[];message='';win.UserData=[];
            delete(holder.Children);
            badge.Text=['MATHEMATICS 3    /    ' currentSubject.code];
            win.Name=['Mathematics 3   |   ' currentSubject.title];
            tool.ItemsData=[];tool.Items={'No topics available'};tool.Tooltip='Topic';
            mode.ItemsData=[];mode.Items={'No tasks available'};mode.Tooltip='Task';
            if isempty(intro)
                intro={['#' currentSubject.title],...
                    ['!No calculators yet. Start ' currentSubject.code '1 in the tutor to add the first task here.'],...
                    ['!Guide    ' currentSubject.guide],...
                    '!Choose Laplace Transform to return to your saved inputs.'};
            end
            state.Text=intro{1}(2:end);state.FontColor=muted;
            fields=uigridlayout(holder,[2 1],'RowHeight',{'fit','1x'},...
                'ColumnWidth',{'1x'},'BackgroundColor',gray,'Padding',[0 8 8 0],'Scrollable','on');
            note(fields,intro{2}(2:end),14,ink,false);
            toggle(true);show(1,1);return
        end
        tool.ItemsData=[];tool.Items=currentSubject.names;
        tool.ItemsData=1:numel(currentSubject.tools);
        tool.Value=lastTopic(subject.Value);
        switchTool([],[])
    end
    function switchTool(~,~)
        if busy || ~available,return;end
        entry=catalog(subject.Value);
        lastTopic(subject.Value)=tool.Value;
        solver=entry.tools{tool.Value};
        tool.Tooltip=entry.names{tool.Value};
        win.Name=['Mathematics 3   |   ' entry.title '   |   ' entry.names{tool.Value}];
        namesHere=solver('@modes');
        mode.ItemsData=[];mode.Items=namesHere;mode.ItemsData=1:numel(namesHere);
        mode.Value=lastModes{subject.Value}(tool.Value);
        switchMode([],[])
    end
    function vals=readForm()
        vals=cell(1,numel(controls));
        for n=1:numel(controls)
            vals{n}=strtrim(strjoin(cellstr(string(controls{n}.Value)),newline));
        end
    end
    function switchMode(~,~)
        if busy || ~available,return;end
        if ~isempty(key),drafts(key)=readForm();end
        busy=true;
        lastModes{subject.Value}(tool.Value)=mode.Value;
        key=sprintf('%s/%d/%d',catalog(subject.Value).code,tool.Value,mode.Value);
        spec=solver('@form',mode.Value);
        configureActions()
        badge.Text=['MATHEMATICS 3    /    ' char(spec.lecture)];
        mode.Tooltip=mode.Items{mode.Value};
        delete(holder.Children);
        n=numel(spec.labels);controls=cell(1,n);
        pairs=[];
        if isfield(spec,'pairs'),pairs=spec.pairs;end
        % Display the method first without changing the existing input tags
        % or the order of the solver's positional arguments.
        order=1:n;
        if isfield(spec,'methodIndex')
            order=[spec.methodIndex order(order~=spec.methodIndex)];
        end
        hasExtras=isfield(spec,'presets') && ~isempty(spec.presets);
        heights={'fit'};
        hasOperator=isfield(spec,'operatorTex') && ~isempty(spec.operatorTex);
        % Let the rendered formula set its height, including tall signs and subscripts.
        if hasOperator,heights=[{'fit'} heights];end
        if hasExtras,heights{end+1}=32;end
        for j=order
            if ismember(j-1,pairs),continue;end
            heights=[heights {'fit',spec.heights(j)}]; %#ok<AGROW>
        end
        heights=[heights {'fit','fit'}];
        fields=uigridlayout(holder,[numel(heights) 2],'RowHeight',heights,...
            'ColumnWidth',{'1x','1x'},'Padding',[0 3 16 8],'RowSpacing',5,...
            'ColumnSpacing',8,'Scrollable','on','BackgroundColor',gray);
        row=1;
        if hasOperator
            tint=[.835 .933 .922];
            strip=uigridlayout(fields,[1 1],'Padding',[0 5 0 5],'RowHeight',{'fit'},...
                'ColumnWidth',{'1x'},'BackgroundColor',tint);
            strip.Layout.Row=row;strip.Layout.Column=[1 2];row=row+1;
            uilabel(strip,'Text',['$$' spec.operatorTex '$$'],'Tag','operatorTex',...
                'Interpreter','latex','FontColor',ink,'FontSize',16,...
                'BackgroundColor',tint,'HorizontalAlignment','center');
        end
        h1=note(fields,char(spec.hint),13,muted,false);
        h1.Layout.Row=row;h1.Layout.Column=[1 2];row=row+1;
        presets=[];
        if hasExtras
            extras=[{'Load a preset...'} reshape(spec.presets,1,[])];
            presets=uidropdown(fields,'Items',extras,'ItemsData',0:numel(extras)-1,...
                'Value',0,'Tag','presets','FontSize',13,'BackgroundColor',white,...
                'FontColor',teal,'ValueChangedFcn',@preset);
            presets.Layout.Row=row;presets.Layout.Column=[1 2];row=row+1;
        end
        for j=order
            if ismember(j,pairs)
                col=1;
            elseif ismember(j-1,pairs)
                col=2;
            else
                col=[1 2];
            end
            label=note(fields,char(spec.labels{j}),14,ink,true);
            label.Layout.Row=row;label.Layout.Column=col;
            tag=sprintf('input%d',j);
            if isfield(spec,'choices') && numel(spec.choices)>=j && ~isempty(spec.choices{j})
                controls{j}=uidropdown(fields,'Items',spec.choices{j},...
                    'FontSize',14,'Tag',tag,'BackgroundColor',white,'FontColor',ink,...
                    'ValueChangedFcn',@dirty);
            else
                controls{j}=area(fields,tag);
            end
            controls{j}.Layout.Row=row+1;controls{j}.Layout.Column=col;
            if ~ismember(j,pairs),row=row+2;end
        end
        foot=note(fields,char(spec.note),13,muted,false);
        foot.Layout.Row=row;foot.Layout.Column=[1 2];
        req=note(fields,catalog(subject.Value).note,12,muted,false);
        req.Layout.Row=row+1;req.Layout.Column=[1 2];
        busy=false;
        toggle(true)
        if isKey(drafts,key),fill(drafts(key),true);else,fill(spec.demo);end
    end
    function configureActions()
        % A task can offer Preview while keeping its answer first on Solve.
        canPreview=available && ((isfield(spec,'inputFirst') && spec.inputFirst) || ...
            (isfield(spec,'canPreview') && spec.canPreview));
        previewBtn.Visible=canPreview;
        if canPreview
            actions.ColumnWidth={110,'1x'};actions.ColumnSpacing=7;
        else
            actions.ColumnWidth={0,'1x'};actions.ColumnSpacing=0;
        end
    end
    function updateWarning(src,event)
        msg='';
        if ~isempty(summary) && isfield(summary,'inputWarning')
            msg=summary.inputWarning;
        elseif isstruct(spec) && isfield(spec,'inputWarning')
            vals=readForm();
            % During ValueChanging, the textbox still holds the previous value.
            if nargin==2 && ~isempty(event)
                ix=str2double(extractAfter(src.Tag,'input'));
                vals{ix}=strjoin(cellstr(string(event.Value)),newline);
            end
            msg=spec.inputWarning(vals);
        end
        if strcmp(notice.Text,msg) && notice.FontSize==fs,return;end
        notice.Text=msg;notice.FontSize=fs;
        if isempty(msg)
            notice.Visible='off';body.RowHeight={0,'1x'};body.RowSpacing=0;
        else
            notice.Visible='on';body.RowHeight={'fit','1x'};body.RowSpacing=6;
        end
    end
    function dirty(src,event)
        if ~available || busy,return;end
        if isempty(summary) && isempty(message) && startsWith(state.Text,'Edited')
            if isfield(spec,'inputWarning'),updateWarning(src,event);end
            return
        end
        if isKey(reports,key),remove(reports,key);end
        summary=[];message='';state.Text='Edited    /    press Solve';state.FontColor=muted;
        show(1,1)
        if isfield(spec,'inputWarning') && ~isempty(event),updateWarning(src,event);end
    end
    function fill(vals,restore)
        for j=1:numel(controls)
            if isa(controls{j},'matlab.ui.control.DropDown')
                controls{j}.Value=char(vals{j});
            else
                controls{j}.Value=cellstr(splitlines(string(vals{j})));
            end
        end
        summary=[];message='';state.Text='Ready    /    press Solve';state.FontColor=teal;
        if nargin>1 && restore && isKey(reports,key)
            saved=reports(key);
            if isequal(saved.values,readForm())
                summary=saved.report;
                state.Text=char(summary.status);state.FontColor=verdictColor(state.Text);
            end
        elseif isKey(reports,key)
            remove(reports,key);
        end
        drawnow
        if ~isvalid(win),return;end
        scroll(fields,'top');show(1,1)
    end
    function preset(~,~)
        if busy || presets.Value==0,return;end
        values=spec.examples{presets.Value};presets.Value=0;loadExample(values)
    end
    function demo(~,~)
        if ~available || busy,return;end
        loadExample(spec.demo)
    end
    function loadExample(values)
        if isfield(spec,'methodIndex')
            values{spec.methodIndex}=controls{spec.methodIndex}.Value;
        end
        fill(values)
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
            editBtn.Visible='on';head.ColumnWidth={'1x',118,64,46};
        else
            form.Visible='on';out.Visible='on';editBtn.Visible='off';head.ColumnWidth={'1x',144,0,50};
            % Reserve room for the operator and scrollbar on short split screens.
            minForm=322;
            if isfield(spec,'operatorTex') && ~isempty(spec.operatorTex),minForm=344;end
            layout.ColumnWidth={max(minForm,min(388,round(.315*win.Position(3)))),'1x'};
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
        if ~busy && (~narrow || ~showForm) 
            if abs(win.Position(3)-widthUsed)>2 || abs(win.Position(4)-heightUsed)>2
                show(view,section)
            end
        end
    end
    function solve(src,~)
        if busy || ~available,return;end
        previewOnly=isequal(src,previewBtn);
        if isKey(reports,key),remove(reports,key);end
        copyResult.Enable='off';
        previewBtn.Enable='off';
        busy=true;summary=[];win.UserData=[];message='';subject.Enable='off';demoBtn.Enable='off';tool.Enable='off';mode.Enable='off';go.Enable='off';go.Text='Calculating...';
        state.Text='Calculating...';state.FontColor=muted;
        delete(page.Children);drawnow
        try
            values=readForm();
            if previewOnly
                s=solver('@preview',mode.Value,values);
            else
                s=solver('@solve',mode.Value,values);
            end
            if ~isvalid(win),return;end
            current=readForm();
            if ~isequal(current,values)
                state.Text='Edited    /    press Solve';state.FontColor=muted;
            else
                summary=s;
                if ~previewOnly
                    reports(key)=struct('values',{values},'report',s);
                end
                state.Text=char(s.status);state.FontColor=verdictColor(state.Text);
            end
        catch err
            if ~isvalid(win),return;end
            summary=[];message=err.message;state.Text='Check input';state.FontColor=red;
        end
        subject.Enable='on';demoBtn.Enable='on';tool.Enable='on';mode.Enable='on';go.Enable='on';go.Text='Solve';busy=false;
        previewBtn.Enable='on';
        toggle(false)
        if ~isempty(summary) && isfield(summary,'startGraph') && summary.startGraph
            show(4,1)
        else
            show(1,1)
        end
    end

    function col=verdictColor(label)
        col=teal;
        if contains(lower(label),{'incorrect','mismatch'}),col=red;
        elseif contains(lower(label),{'inconclusive','unverified','direct only'}),col=[.60 .34 0];
        elseif contains(lower(label),'numerical'),col=[.08 .36 .67];
        end
    end
    function copyExpression(~,~)
        pick=copyResult.Value;copyResult.Value=0;
        if busy || pick==0 || pick>size(copies,1),return;end
        try
            clipboard('copy',copies{pick,2});
            copyResult.Items{1}='Copied';
        catch
            uialert(win,'Windows could not copy the expression. Please try again.','Clipboard unavailable');
        end
    end
    function offerResults()
        copies=cell(0,2);
        if ~isempty(summary)
            copies=expressionsForCopy(summary,solver,mode.Value);
            if isfield(spec,'methodIndex') && isfield(summary,'commands') && ~isempty(summary.commands)
                % Executable commands must bypass the algebra clipboard substitutions.
                copies(end+1,:)={'MATLAB code',strjoin(summary.commands,newline)};
            end
        end
        copyResult.ItemsData=[];
        copyResult.Items=[{'Copy result...'} reshape(copies(:,1),1,[])];
        copyResult.ItemsData=0:size(copies,1);
        copyResult.Value=0;copyResult.Enable=~isempty(copies);
        state.Tooltip=state.Text;
    end
    function show(whichView,number)
        if busy || ~isvalid(win),return;end
        busy=true;
        delete(page.Children)
        win.UserData=summary;
        updateWarning()
        offerResults()
        if isempty(summary),whichView=1;end
        view=whichView;
        for i=1:4
            tab{i}.Enable=i==1 || (~isempty(summary) && ((i~=4 || ~isempty(summary.graphs)) && (i~=3 || ~isempty(summary.checks)) && (i~=2 || ~isempty(summary.working))));
            if view==i
                tab{i}.BackgroundColor=ink;tab{i}.FontColor=white;
            else
                tab{i}.BackgroundColor=gray;tab{i}.FontColor=ink;
            end
        end
        commands={};
        answerOnly=isstruct(spec) && isfield(spec,'answerOnly') && spec.answerOnly;
        if isstruct(spec) && isfield(spec,'canPreview') && spec.canPreview && ...
                isstruct(summary) && strcmp(summary.status,'Preview')
            answerOnly=true;
        end
        plotMode=isstruct(spec) && isfield(spec,'plotMode') && spec.plotMode;
        tabs.Visible=~answerOnly;
        if plotMode
            tab{1}.Text='Expression';tab{2}.Visible='off';tab{3}.Visible='off';
            tabs.ColumnWidth={'1x',0,0,'1x'};
        else
            tab{1}.Text='Answer';tab{2}.Visible='on';tab{3}.Visible='on';
            tabs.ColumnWidth={'1x','1x','1x','1x'};
        end
        page.BackgroundColor=white;
        if isempty(summary)
            titles={'Input'};pages={{'!Edit the inputs, then press Solve.'}};
            if strcmp(previewBtn.Visible,'on')
                pages={{'!Preview checks your expression. Solve gives the result.'}};
                if plotMode,pages={{'!Preview checks your expression. Solve draws your graph.'}};end
            end
            if ~isempty(intro),pages={intro};end
            if ~isempty(message),pages={{'#Check input',['!' message]}};end
        elseif view==1
            page.BackgroundColor=pale;
            titles={'Answer'};
            answerLines=reshape(summary.answer,1,[]);
            inputLines=reshape(summary.preview,1,[]);
            if isfield(summary,'commands'),commands=summary.commands;end
            if isfield(spec,'methodIndex') && ~isempty(commands)
                answerLines{end+1}='#MATLAB commands';
            end
            if isfield(spec,'inputFirst') && spec.inputFirst
                if ~isempty(answerLines),answerLines=[{['#' char(summary.status)]} answerLines];end
                pages={[inputLines answerLines]};
            else
                pages={[answerLines inputLines]};
            end
        elseif view==4
            titles=summary.graphs;
        elseif view==2
            if isfield(summary,'workTabs') && ~isempty(summary.workTabs)
                titles=summary.workTabs;pages=summary.workPages;
            else
                [titles,pages]=workPages(summary.working);
            end
        else
            [titles,pages]=workPages(summary.checks);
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
            if answerOnly,out.RowHeight={34,0,0,'1x'};end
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
                ax=uiaxes(grid);summary.plot(ax,section,fs/14)
            else
                paintPage(page,pages{section},fs,ink,teal,cache,areaWidth,commands);
            end
        catch err
            if ~isvalid(win),return;end
            delete(page.Children);
            paintPage(page,{'#Display unavailable',['!' err.message]},fs,ink,red,cache,areaWidth)
        end
        busy=false;
        if isvalid(win) && (~narrow || ~showForm) && ...
                (abs(win.Position(3)-widthUsed)>2 || abs(win.Position(4)-heightUsed)>2)
            resize([],[])
        end
    end
end

function pairs=expressionsForCopy(r,solver,task)
% Copy algebra, never a formatted TeX label or a sampled graph.
pairs=cell(0,2);
if isfield(r,'reuse')
    for k=1:size(r.reuse,1),put(r.reuse{k,1},r.reuse{k,2});end
end
if isequal(solver,@Math3Algebra) && isfield(r,'result') && ~isfield(r,'intervals')
    if iscell(r.result)
        for k=1:numel(r.result),put(sprintf('Result %d',k),r.result{k});end
    else
        put('Result',r.result);
    end
elseif isequal(solver,@FourierTransform)
    if isfield(r,'generic') && r.generic,return;end
    switch task
        case {1,2,3,4,5,7,8,11,12}
            name='F(w)';
            if task==5,name='G(w)';elseif task==7,name='H(w)';elseif task==12,name='Output spectrum';end
            getField(r,'F',name);
            pickFields(r,{'re','im','magnitude','phase','U','V','density','Et','Ew'},...
                {'Real part','Imaginary part','Magnitude','Phase (rad)','U(w)','V(w)','Energy density','E (time)','E (frequency)'});
        case 6
            getField(r,'g','g(t)');
        case 10
            pickFields(r.result,{'E','P'},{'Energy','Power'});
        case {13,14,15}
            a=r.result;
            label='G(jw)';if task==13,label='F(w)';end
            pickFields(a,{'G','F','h','magnitude','phase'},{'G(s)',label,'h(t)','Gain','Phase (rad)'});
            if isfield(a,'input') && isstruct(a.input)
                pickFields(a.input,{'U','Y','outputMagnitude','y'},{'U(w)','Y(w)','Output magnitude','Steady y(t)'});
            end
    end
end
    function pickFields(data,keys,titles)
        for j=1:numel(keys),getField(data,keys{j},titles{j});end
    end
    function getField(data,field,name)
        if isfield(data,field),put(name,data.(field));end
    end
    function put(name,value)
        if isempty(value) || ~(isa(value,'sym') || isnumeric(value) || ischar(value)),return;end
        if isa(value,'sym') && ~isscalar(value)
            rows=cell(1,size(value,1));
            for row=1:size(value,1)
                entries=arrayfun(@char,value(row,:),'UniformOutput',false);
                rows{row}=strjoin(entries,', ');
            end
            raw=['[' strjoin(rows,'; ') ']'];
        elseif isnumeric(value),raw=mat2str(value,16);
        else,raw=char(value);
        end
        if strcmp(name,'Phase (rad)') && contains(raw,'piecewise(') && isfield(r,'F') && ~isempty(r.F)
            name='Phase (nonzero)';
            if isfield(r,'re'),x=r.re;y=r.im;else,x=real(r.F);y=imag(r.F);end
            raw=['atan2(' char(y) ',' char(x) ')'];
        end
        if contains(raw,{'NaN','undefined','RootOf','int(','limit(','ilaplace('}),return;end
        raw=regexprep(raw,'(?<=[0-9])i\>','*j');
        raw=regexprep(raw,'\<i\>','j');
        raw=regexprep(raw,'\<heaviside\(','H(');
        raw=regexprep(raw,'\<dirac\(','delta(');
        pairs(end+1,:)={char(name),raw};
    end
end

function catalog=subjectCatalog()
% Add a topic by appending its label and its function handle in the same
% position. Keep the LT order stable. A subject with no tools is a guide
% only. Do not register unimplemented tasks.
catalog(1)=struct('code','LT','title','Laplace Transform',...
    'guide','Laplace-MATLAB-Guide.md','symbolic',true,...
    'names',{{'Signals and transforms','Differential equations','System analysis'}},...
    'tools',{{@LaplaceTransform,@DifferentialEquations,@SystemAnalysis}},...
    'note','Use * for products and ^ for powers. Time in seconds. Requires Symbolic Math Toolbox.');
catalog(2)=struct('code','FT','title','Fourier Transform',...
    'guide','Fourier-MATLAB-Guide.md','symbolic',true,...
    'names',{{'Continuous Fourier','Discrete Fourier'}},...
    'tools',{{@FourierTransform,@DiscreteFourier}},...
    'note','Use * and ^. Time in s, rate in Hz and w in rad/s. Requires Symbolic Math Toolbox.');
catalog(3)=struct('code','VC','title','Vector Calculus',...
    'guide','Vector Calculus-MATLAB-Guide.md','symbolic',true,...
    'names',{{'Fields and derivatives'}},'tools',{{@VectorFields}},...
    'note','Use * and ^. Vectors use [x,y,z]. Symbolic Math Toolbox required.');
catalog(4)=struct('code','General','title','General',...
    'guide','MATLAB-Guide.md','symbolic',true,...
    'names',{{'Symbolic algebra'}},'tools',{{@Math3Algebra}},...
    'note','Use * for products, ^ for powers and i or j for the imaginary unit. Requires Symbolic Math Toolbox.');
end

function [titles,pages]=workPages(L)
% Group short related sections but keep long derivations separate.
L=reshape(L,1,[]);idx=find(startsWith(L,'#'));
if isempty(idx) || idx(1)~=1,idx=[1 idx];end
idx=[idx numel(L)+1];titles={};pages={};k=1;
while k<numel(idx)
    last=k+1;
    while last<numel(idx) && idx(last+1)-idx(k)<=9
        last=last+1;
    end
    pages{end+1}=L(idx(k):idx(last)-1); %#ok<AGROW>
    name=regexprep(L{idx(k)},'^#\d*\s*','');
    if ~startsWith(L{idx(k)},'#'),name='Calculation';end
    if numel(name)>28,name=[name(1:25) '...'];end
    titles{end+1}=name; %#ok<AGROW>
    k=last;
end
end

function paintPage(parent,lines,fs,ink,accent,cache,areaWidth,commands)
% Measure each rendered formula in a separate intrinsic-width column.
% A nested fraction therefore takes both its true height and true width.
% Widths are cached by font size and formula, never by the screen size.
lines=cellfun(@strtrim,lines(:).','UniformOutput',false);
margin=64;mathSize=fs+3;
width=max(110,areaWidth-margin);
id=0;
for pass=1:18
    widths=measureLines(parent,lines,mathSize,cache);
    big=find(widths>width);
    if isempty(big),break;end
    for j=fliplr(big(:).')
        z=lines{j};
        [pair,id]=splitEquation(z,id);
        if pass==18 || isempty(pair)
            % An indivisible, excessively long numeral or unsupported token.
            % Retain all characters and explicitly label the exact source.
            pair={'!Exact LaTeX for an indivisible expression',['!' z]};
        end
        lines=[lines(1:j-1) pair lines(j+1:end)];
    end
end
hasCode=nargin>=8 && ~isempty(commands);
codeRow=0;
if hasCode
    % A report can place its commands immediately after the answer. Other
    % reports keep their existing full-height box after the input and result.
    marker=find(strcmp(lines,'#MATLAB commands'),1);
    if isempty(marker)
        lines{end+1}='#MATLAB commands';
        codeRow=numel(lines)+1;
    else
        lines{marker}='#MATLAB commands    /    Copy result > MATLAB code';
        codeRow=marker+1;
    end
    lines=[lines(1:codeRow-1) {''} lines(codeRow:end)];
end
rows=repmat({'fit'},1,numel(lines));
if hasCode
    columns=max(10,floor((width-18)/(.65*fs)));
    count=sum(max(1,ceil(cellfun(@numel,commands)/columns)));
    rows{codeRow}=max(92,24+(fs+7)*count);
    if ~isempty(marker),rows{codeRow}=min(210,rows{codeRow});end
end
g=uigridlayout(parent,[numel(rows) 1],'ColumnWidth',{'1x'},...
    'RowHeight',rows,'Padding',[15 16 24 16],...
    'BackgroundColor',parent.BackgroundColor,'Scrollable','on','RowSpacing',11);
for j=1:numel(lines)
    z=lines{j};
    if j==codeRow
        uitextarea(g,'Editable','off','Tag','matlabCommands','Value',commands,...
            'WordWrap','on','FontName','Consolas','FontSize',fs,'FontColor',ink,...
            'BackgroundColor',[1 1 1],'Tooltip','Select and copy the commands to run in MATLAB.');
    elseif startsWith(z,'#') || startsWith(z,'!')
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

function widths=measureLines(parent,lines,sz,cache)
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
        if all(w>0) && ~any(w==31 & pos(:,4).'==22) && isequal(w,last)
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

function [pair,id]=splitEquation(z,id)
% Only break outside braces, exponents, function arguments and brackets.
% Inside a large fraction or grouped product define an auxiliary quantity
% instead of cutting through a denominator or stretching a delimiter.
pair={};idx=cutPositions(z);n=numel(z);
% Keep the two atan2 coordinates separate when the full phase is too wide.
prefix='\theta(\omega)=\mathrm{atan2}\left(';
if startsWith(z,prefix) && endsWith(z,'\right)')
    inner=z(numel(prefix)+1:end-numel('\right)'));
    cuts=cutPositions(inner);commas=cuts(inner(cuts)==',');
    if isscalar(commas)
        pair={'\theta(\omega)=\mathrm{atan2}(Q,P)',...
            ['Q=' inner(1:commas-1)],['P=' inner(commas+1:end)]};
        return
    end
end
if ~isempty(idx)
    % Prefer intact list elements and individual polynomial terms.
    % Reserve a product split for terms that are themselves too wide.
    cuts=idx(z(idx)==',');
    if isempty(cuts),cuts=idx(ismember(z(idx),'+-'));end
    if ~isempty(cuts),idx=cuts;end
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
        if b-a>max(9,amount) && ~isempty(cutPositions(z(a+1:b)))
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

function idx=cutPositions(z)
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

