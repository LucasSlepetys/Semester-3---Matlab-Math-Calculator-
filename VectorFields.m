function [a,steps,r]=VectorFields(mode,varargin)
%VECTORFIELDS  Real Cartesian fields. Run Math3('VC') for the interface.
% [v,steps,r]=VectorFields('field','[2*x-y,x^2]','[1,2]')
% g=VectorFields('gradient','x*exp(y)','[1,0]')       % point optional
% d=VectorFields('gradient','x*exp(y)','[1,0]','[2,3]') % rate along u
% b=VectorFields('partial','[x*y,y^3]','x,y','[1,2]')  % x first
% f=VectorFields('potential','[3*x^2,4*y]')          % representative
% h=VectorFields('levels','x^2+2*y^2','3')           % zero residual
% a=VectorFields('divcurl','[x*y,y-z,z*x]','[1,2,0]') % a.divergence, a.curl
% a=VectorFields('divcurl','x^2*y','','Gradient of scalar phi')
% Inverse trig accepts both arccos(x) and acos(x), in radians.
% l=VectorFields('laplacian','x^3*y-2*y^2','Laplacian','[1,2]')
% c=VectorFields('laplacian','[x*y,y*z,x*z]','curl(curl F)')
% w=VectorFields('maxwell','[x,y,z]','[0,x,0]') % required sources and residuals
% I=VectorFields('line','x+y','y=x^2','dy','0','2')
% I=VectorFields('line','[y,2*x]','[0,0] -> [1,2]','F dot dr')
% W=VectorFields('endpoints','[2*x+y,x+4*y]','[0,1]','[2,3]')
% W=VectorFields('endpoints','x*z+y^2','[0,1,1]','[1,1,2]')
% I=VectorFields('double','x+y','0 <= x <= 1, x <= y <= 2','dy dx')
% V=VectorFields('triple','1','0 <= x <= 1, 0 <= y <= x, 0 <= z <= y')
% W=VectorFields('green','[-y,x]','[0,0] -> [2,0] -> [0,3]','dy dx','','Verify - counterclockwise')
% A=VectorFields('surface','1','z=x+y','0 <= x <= 2, 0 <= y <= 1')
% G=VectorFields('gauss','[x*y,y,z]','0 <= x <= 2, 0 <= y <= 3, 0 <= z <= 1')
% S=VectorFields('stokes','[0,x,0]','0 <= x <= 2, 0 <= y <= 3, 0 <= z <= 1','z max')
% Direct calls use the same field order as @form, without demo inputs.
a=[];steps={};r=[];
if nargin==0,Math3('VC',@VectorFields);return;end
names={'Field and point','Contours and level sets','Partial derivatives',...
    'Gradient and direction','Potential from gradient','Divergence and curl',...
    'Laplacian and identities','Maxwell equations','Line integrals','Work by endpoints',...
    'Double integral','Triple integral','Green''s theorem',...
    'Surface integral','Gauss'' theorem','Stokes'' theorem'};
keys={'field','levels','partial','gradient','potential','divcurl','laplacian','maxwell','line','endpoints','double','triple','green','surface','gauss','stokes'};
if isequal(mode,'@modes'),a=names;return;end
if isequal(mode,'@form'),a=formVC(varargin{1});return;end
ui=isequal(mode,'@solve') || isequal(mode,'@preview');
if ui
    id=varargin{1};values=varargin{2};
else
    if isnumeric(mode),id=mode;else,id=find(strcmpi(mode,keys)|strcmpi(mode,names),1);end
    values=varargin;
end
if ~isscalar(id)||~ismember(id,1:numel(keys)),error('VC:Task','Choose field, levels, partial, gradient, potential, divcurl, laplacian, maxwell, line, endpoints, double, triple, green, surface, gauss or stokes.');end
r=calculateVC(id,keys{id},values,isequal(mode,'@preview'));
if ui,a=r;return;end
a=r.result;steps=r.working;
if ~isempty(r.inputWarning),warning('VC:JoinedCoordinates','%s',r.inputWarning);end
end

function s=formVC(id)
s.lecture='VC1';s.canPreview=true;
s.inputWarning=@(v) variableWarningVC(v,id);
field='Field, e.g. x*y or [x*y, x^2]';scalar='Scalar field, e.g. x^2 + sin(y)';
pt='Point P (optional)';box='Plot +/-';dim='Coordinates';opts={'Auto','2D (x,y)','3D (x,y,z)'};
choice='All first and pure second';
switch id
    case 1
        s.labels={field,pt,box,'Your value at P (optional)',dim};s.pairs=2;
        s.heights=[62 35 35 40 33];s.choices={[],[],[],[],opts};
        s.operatorTex='\phi(P)\quad\mathrm{or}\quad\mathbf F(P)';
        s.hint='A scalar assigns a number, a vector assigns an arrow. Enter P or leave it blank for the whole field.';
        s.presets={'Point value - scalar','Vector and length - 2D','Vector and length - 3D'};
        s.examples={{'x^2-2*y','[2,-1]','3','','Auto'},...
            {'[-2*y,x]','[1,2]','4','','Auto'},{'[y-z,z-x,x-y]','[1,0,2]','3','','Auto'}};
    case 2
        s.labels={scalar,'Level c (optional)',box,dim};s.pairs=2;
        s.heights=[64 35 35 33];s.choices={[],[],[],opts};
        s.operatorTex='\phi(x,y)=c\quad\mathrm{or}\quad\phi(x,y,z)=c';
        s.hint='A level set joins points with the same value c. Contours in 2D, surfaces in 3D. Blank c gives the family.';
        s.presets={'Level lines - affine','Level curves - shifted circles','Level surfaces - spheres'};
        s.examples={{'2*x-3*y','','4','Auto'},{'(x+1)^2+(y-2)^2','4','5','Auto'},...
            {'x^2+y^2+(z-1)^2','5','4','Auto'}};
    case 3
        s.labels={field,'Differentiate in this order',pt,box,'Your selected derivative (optional)',dim};
        s.heights=[58 32 34 34 38 32];s.pairs=3;
        s.choices={[],{choice,'x','y','z','x,x','y,y','z,z','x,y','y,x','x,z','z,x','y,z','z,y'},[],[],[],opts};
        s.operatorTex='\mathrm{Example}\quad\partial_x\mathbf F=(P_x,Q_x,R_x)';
        s.hint='Vary one coordinate, holding the others fixed. For x,y take x first. Select one derivative to plot it.';
        s.presets={'Partial derivatives - vector','Mixed partial - scalar','Second partial - at a point'};
        s.examples={{'[x^2*y, y*z^2, x+z]',choice,'','3','','Auto'},...
            {'x*exp(x*y)','x,y','','3','','Auto'},{'[x*y^3,x^2-y]','y,y','[2,1]','3','','Auto'}};
    case 4
        s.labels={scalar,pt,'Direction u','Your gradient or rate (optional)',dim,box};
        s.pairs=[2 5];s.heights=[62 36 36 41 34 34];s.choices={[],[],[],[],opts,[]};
        s.operatorTex='\nabla\phi\ \mathrm{(vector)}\qquad D_{\hat u}\phi\ \mathrm{(rate)}';
        s.hint='The gradient (grad) points up the steepest slope. Enter u for the rate along u per unit length, blank for grad.';
        s.presets={'Gradient - at a point','Directional rate - oblique','Gradient - three coordinates'};
        s.examples={{'x^2+3*y^2','[1,-1]','','','Auto','3'},...
            {'sin(x)+x*y','[0,2]','[3,4]','','Auto','3'},...
            {'exp(x-y)*cos(z)','[0,1,pi/3]','','','Auto','3'}};
    case 5
        s.labels={'Vector field F = grad phi','Your potential (optional)',box};
        s.heights=[72 54 34];s.choices={[],[],[]};
        s.operatorTex='\mathbf F=\nabla\phi\quad\longrightarrow\quad\phi+C';
        s.hint='Find a scalar potential for a conservative field. Its gradient must give F. Adding a constant leaves F unchanged.';
        s.presets={'Recover potential - 2D','Recover potential - 3D','Compatibility - test a field'};
        s.examples={{'[2*x+y,x+cos(y)]','','3'},{'[y+z,x+2*y,x+3*z^2]','','3'},{'[-2*y,x]','','3'}};
    case 6
        s.lecture='VC2';
        given={'Vector field F','Gradient of scalar phi','Angular velocity x r'};
        s.labels={'Field, potential or angular velocity',pt,'Given', ...
            'Your divergence','Your curl',box,dim};
        s.heights=[47 31 30 34 34 31 31];s.pairs=[4 6];
        s.choices={[],[],given,[],[],[],opts};
        s.operatorTex='\nabla\cdot\mathbf F\ \mathrm{(scalar)}\qquad\nabla\times\mathbf F\ \mathrm{(vector)}';
        s.hint='Divergence (div) measures local net outflow. Curl (rot) measures local spin. In 2D use its signed z component.';
        s.presets={'Divergence and curl - 3D','Planar curl - signed','Gradient then divergence','Rotation - axis and curl'};
        s.examples={{'[x*y+z, y^2-z, x*z+y]','[1,-1,2]',given{1},'','','3','Auto'},...
            {'[x^2-2*y, 3*x-y]','',given{1},'','','3','Auto'},...
            {'x^2*y+sin(z)','[2,1,pi/3]',given{2},'','','3','Auto'},...
            {'[1,-2,2]','',given{3},'','','3','Auto'}};
    case 7
        s.lecture='VC3';
        ops={'Laplacian','div(grad phi)','curl(grad phi)','div(curl F)',...
            'grad(div F)','curl(curl F)','Vector identity'};
        s.labels={'Scalar or vector field','Operation',pt,'Your result (optional)',box,dim};
        s.heights=[54 32 34 36 33 33];s.pairs=[3 5];
        s.choices={[],ops,[],[],[],opts};
        s.operatorTex='\Delta\phi=\nabla^2\phi\qquad \Delta\mathbf F=(\Delta P,\Delta Q,\Delta R)';
        s.hint='The scalar Laplacian is div(grad phi). For a proof of curl(grad) or div(curl), leave the field blank.';
        s.presets={'Scalar Laplacian','Harmonic test','Curl of a gradient','Divergence of a curl','Vector identity'};
        s.examples={{'x^3*y-2*y^2',ops{1},'[1,2]','','3','Auto'},...
            {'exp(x)*cos(y)',ops{1},'','','3','Auto'},...
            {'sin(x*y)+y*z^2',ops{3},'','','3','Auto'},...
            {'[x*y^2,sin(z*x),y*z]',ops{4},'','','3','Auto'},...
            {'[x^2*y,z^2+x*y,x*z^2]',ops{7},'','','3','Auto'}};
    case 8
        s=maxwellFormVC(s);return
    case 9
        s=lineFormVC(s);return
    case 10
        s=endpointsFormVC(s);return
    case {11,12,13}
        s=regionFormVC6(s,id);return
    case {14,15,16}
        s=surfaceFormVC7(s,id);return
    otherwise,error('VC:Task','Unknown task.')
end
s.note='P and u use [x,y] or [x,y,z]. Auto includes z when used. Plot +/- is the half-width around P or zero.';
if id==5,s.note='Use [P,Q] or [P,Q,R]. Check smoothness and holes in the domain. Plot +/- sets the half-width.';end
if id==6
    s.note=['Examples for Given are [x*y,y*z,z*x], x*y^2 or constant [1,0,2] for rotation. ' ...
        'Use [1,2] or [1,2,3] for a point. Plot +/- sets the half-width. Auto counts coordinates.'];
end
if id==7
    s.note='Use [1,2] or [1,2,3] for P. With P, check the value there. Vector identity compares the two formulas for the vector Laplacian. Plot +/- sets the half-width.';
end
if id~=5
    s.note=[s.note ' Pieces, one per line: x+y, -1 <= x < 2 or x+y | -1 | 2 (x). Also abs(x) <= 1.'];
end
s.hint=[s.hint ' Presets replace all inputs.'];s.demo=s.examples{1};
end

function msg=variableWarningVC(v,id)
% Match whole variable names before simplification, even in a cancelled term.
% Leave parameters intact. Only the field can have a label on the left.
msg='';
if id==3,v{2}='';end  % xy is also valid shorthand for the derivative order
v{1}=regexprep(v{1},'(?m)^\s*[A-Za-z]\w*(?:\([xyz](?:,\s*[xyz])*\))?\s*=(?!=)','');
% Only familiar unary functions followed by coordinates. Names such as
% cost, sinx_0 and Hx (a field component) can be intentional parameters.
trig='(?:sin|cos|tan|cot|sec|csc)';
unary=['(?:a|arc)?' trig 'h?|ar' trig 'h|sinc|exp|log10|log|ln|sqrt|abs|' ...
    'sign|sgn|erfc?|floor|ceil|round|real|imag|conj|angle'];
pattern=['^(?:[xyz]{2,}|(?:' unary ')[xyz]+)$'];
if id==14
    pattern=['^(?:[xyzuv]{2,}|(?:' unary ')[xyzuv]+)$'];
end
if id==9
    % In a path, cost can be a missed pair of parentheses in cos(t).
    pattern=['^(?:[xyzt]{2,}|(?:' unary ')[xyzt]+)$'];
end
tokens=unique(regexp(strjoin(v,newline),'[A-Za-z]\w*','match'),'stable');
names=tokens(~cellfun('isempty',regexp(tokens,pattern,'once')));
if id==9 && isempty(regexp(v{2},'\<cost\>','once')),names=setdiff(names,{'cost'},'stable');end
if isempty(names),return;end
% Keep the notice compact even for a long expression.
count=numel(names);names=names(1:min(3,count));
examples=cell(size(names));
for k=1:numel(names)
    if id==9||id==14,arg=regexprep(names{k},['^(?:' unary ')'],'');else,arg=regexp(names{k},'[xyz]+$','match','once');end
    fn=names{k}(1:end-numel(arg));
    if numel(arg)>12
        msg='Check variable names. Use parentheses for functions and * for products, e.g. sin(x) and x*y.';
        return
    end
    examples{k}=strjoin(cellstr(arg(:))','*');
    if ~isempty(fn),examples{k}=[fn '(' examples{k} ')'];end
end
if count==1
    msg=[names{1} ' is one variable, constant in x, y and z. Did you mean ' examples{1} '?'];
    if id==9||id==14,msg=[names{1} ' is one variable. Did you mean ' examples{1} '?'];end
else
    more='';if count>3,more=sprintf(' and %d more',count-3);end
    msg=[strjoin(names,', ') more ' are variable names. Did you mean ' strjoin(examples,', ') '?'];
end
end

function r=calculateVC(id,mode,v,preview)
s=formVC(id);n=numel(s.labels);
if isempty(v)||numel(v)>n,error('VC:Input','Enter a field and check the number of inputs.');end
v(end+1:n)={''};
for j=1:n
    z=v{j};
    if isempty(z),v{j}='';
    elseif isnumeric(z)
        % The expression parser expects commas. mat2str emits spaces for rows.
        v{j}=strrep(mat2str(z,16),' ',',');
    elseif isa(z,'sym'),v{j}=vecSourceVC(z);
    else,v{j}=strtrim(char(join(string(z),newline)));
    end
    v{j}=replace(v{j},{'−','–','·','×','÷','π','²','³','.*','./','.^'},{'-','-','*','*','/','pi','^2','^3','*','/','^'});
    % Translate only function calls, keeping parameters like arccosx intact.
    % Both arsinh(x) and arcsinh(x) denote MATLAB's asinh(x).
    if contains(v{j},'ar')
        v{j}=regexprep(v{j},'(?<![A-Za-z_])arc((?:sin|cos|tan|cot|sec|csc)h?|tan2)(?=\s*\()','a$1');
        v{j}=regexprep(v{j},'(?<![A-Za-z_])ar((?:sin|cos|tan|cot|sec|csc)h)(?=\s*\()','a$1');
    end
end
if id>=14
    r=solveVC7(id,mode,v,preview,s);return
end
if id>=11
    r=regionSolveVC6(id,mode,v,preview,s);
    return
end
if id==10
    r=endpointsVC(v,preview,s);
    return
end
if id==9
    r=lineVC(v,preview,s);
    return
end
if id==8
    r=maxwellVC(v,preview,s);
    return
end
point='';direction='';level='';order='';dim='';guess='';curlGuess='';kind=0;
switch id
    case 1,[point,width,guess,dim]=v{2:5};
    case 2,[level,width,dim]=v{2:4};
    case 3,[order,point,width,guess,dim]=v{2:6};
    case 4,[point,direction,guess,dim,width]=v{2:6};
    case 5,[guess,width]=v{2:3};
    case 6
        [point,given,guess,curlGuess,width,dim]=v{2:7};
        if isempty(given),given=s.choices{3}{1};end
        kind=find(strcmpi(given,s.choices{3}),1);
        if isempty(kind),error('VC:Given','Choose a vector field, scalar potential or angular velocity.');end
    case 7
        [op,point,guess,width,dim]=v{2:6};
        if isempty(op),op=s.choices{2}{1};end
        method=find(strcmpi(op,s.choices{2}),1);
        if isempty(method),error('VC:Operation','Choose an operation from the list.');end
        if isempty(v{1}) && ismember(method,[3 4])
            r=proofReportVC(method,point,guess,dim,preview);
            return
        end
end
if isempty(width),width='3';end
if isempty(dim),dim='Auto';end
if id==3
    if isempty(order),order=s.demo{2};end
    order=lower(regexprep(order,'\s+',''));
    if any(strcmp(order,{'all','allfirstandpuresecond'}))
        order='all';
    elseif ~isempty(regexp(order,'^[xyz],?[xyz]?$','once')) && ~endsWith(order,',')
        order=strrep(order,',','');
    else
        error('VC:Order','Choose a coordinate or two successive coordinates.');
    end
end
% Keep assumptions local. General validates the symbols and allowed operators.
xyz=[sym('x') sym('y') sym('z')];
[pt,ptRow]=optionalVC(point,'P');[u,uRow]=optionalVC(direction,'u');
[k,kRow]=optionalVC(level,'c');[mine,mineRow]=optionalVC(guess,'Your answer');
[mineCurl,curlRow]=optionalVC(curlGuess,'Your curl');
if id==6 && ~isempty(mine)
    if ~isscalar(mine),error('VC:DivCheck','Divergence is a scalar. Use the other check box for curl.');end
    mineRow=echoVC('D_{\rm yours}',guess,mine);
end
[span,~]=entryVC(width,'Plot range');
if ~isscalar(span)||~isempty(symvar(span))||~isreal(double(span))||~isfinite(double(span))||double(span)<=0
    error('VC:Span','Use a finite positive plot half-width, e.g. 3 or 2*pi.');
end
span=double(span);
[f,source,cut,labels]=fieldVC(v{1},id);
ids=unique([xyz reshape(symvar([f pt u k mine mineCurl]),1,[])],'stable');
if id==2 && isempty(k)
    kAuto=sym('c');ix=0;
    while ismember(kAuto,ids),kAuto=sym(sprintf('c_%d',ix));ix=ix+1;end
    ids(end+1)=kAuto;
end
old=assumptions(ids);restore=onCleanup(@()restoreVC(ids,old));
for h=1:numel(ids),assume(ids(h),'real');end
if any(~ismember([numel(pt),numel(u)],[0 2 3])),error('VC:Size','P and u take two or three components in brackets.');end
if ~isempty(k) && ~isscalar(k),error('VC:Level','Use a single real number or constant for c.');end
if ~isempty(intersect(symvar(sym([pt u k])),xyz)),error('VC:Constant','P, u and the level must be constant in x, y and z.');end
if ~isempty(u) && zeroVC(u),error('VC:Direction','A zero vector has no direction. Enter a nonzero vector.');end
if ismember(id,[2 4]) && ~isscalar(f),error('VC:Scalar','This task takes a scalar field. Use Partial derivatives for a vector.');end
if id==5 && isscalar(f),error('VC:Vector','Enter a vector such as [P,Q] or [P,Q,R].');end
if ~isempty(cut) && id==5,error('VC:Pieces','Check each smooth region separately, then match the potentials across boundaries.');end
useZ=ismember(xyz(3),symvar(f))||contains(order,'z')||numel(f)==3||numel(pt)==3||numel(u)==3||...
    ~isempty(regexp(v{1},'\<z\>','once'));
switch lower(dim)
    case 'auto',n=2+useZ;
    case {'2d (x,y)','2d'},n=2;
    case {'3d (x,y,z)','3d'},n=3;
    otherwise,error('VC:Dim','Choose Auto, 2D or 3D.');
end
if (useZ && n==2)|| any(~ismember([numel(pt),numel(u)],[0 n])) || (~isscalar(f)&&numel(f)~=n)
    error('VC:Dim','Match the field, point, direction and coordinate count. Use 3 entries if z is a coordinate.');
end
q=xyz(1:n);
if id==7
    if ismember(method,[2 3]) && ~isscalar(f),error('VC:Scalar','The inner gradient needs a scalar field.');end
    if method>=4 && isscalar(f),error('VC:Vector','This operation needs a vector field, e.g. [x*y,y*z,z*x].');end
    if ~isempty(mine)
        sizes=[numel(f) 1 3 1 n n n];
        if numel(mine)~=sizes(method),error('VC:Check','Your result needs %d component(s) for this operation.',sizes(method));end
    end
end
if id==6
    if kind==1 && isscalar(f),error('VC:Vector','Enter [P,Q] or [P,Q,R]. For a scalar potential, change Given to Gradient of scalar phi.');end
    if kind==2 && ~isscalar(f),error('VC:Scalar','Enter one scalar potential, or select Vector field F.');end
    if kind==3 && (numel(f)~=3 || ~isempty(cut) || ~isempty(intersect(symvar(f),q)))
        error('VC:Rotation','Use a constant angular velocity [a,b,c]. For a spatially varying velocity enter F directly.');
    end
    if ~isempty(mineCurl)
        if numel(mineCurl)~=3 && ~(n==2 && isscalar(mineCurl))
            error('VC:CurlCheck','Enter curl as [Cx,Cy,Cz]. In 2D the signed z component alone also works.');
        end
        curlRow=echoVC('C_{\rm yours}',curlGuess,mineCurl);
    end
end
r.inputWarning=s.inputWarning(v);
r.status='Calculated';r.answer={};r.working={};r.checks={};r.reuse=cell(0,2);
r.preview={'#What MATLAB read'};r.result=[];r.target=[];r.plot=[];r.graphs={};
r.field=f;r.q=q;r.point=pt;r.direction=u;r.level=k;r.mode=mode;
if isscalar(f),letter='\phi';else,letter='\mathbf{F}';end
if kind==3,letter='\Omega';end
args=vecVC(q);if kind==3,args='';end
if isempty(cut)
    r.preview=[r.preview echoVC([letter args],source,f)];
else
    for j=1:numel(source)
        r.preview=[r.preview echoVC(letter,source{j},labels.values{j}) labels.regions(j)]; 
    end
    r.preview{end+1}='!Unspecified regions have value zero. Derivatives apply inside each smooth region only.';
end
if id==6
    if kind==2,r.preview{end+1}='\mathbf F=\nabla\phi';end
    if kind==3,r.preview{end+1}='\mathbf F=\Omega\times(x,y,z)';end
    if n==2,r.preview{end+1}='!Planar field in xy. Positive z points out of the page.';end
end
if id==7
    r.operation=s.choices{2}{method};
    r.preview{end+1}=['!Operation - ' r.operation '. Differentiate in space before evaluating at P.'];
end
r.preview=[r.preview ptRow uRow kRow mineRow curlRow];
r.preview{end+1}=['!Real Cartesian coordinates ' char(strjoin(arrayfun(@char,q,'UniformOutput',false),', ')) '. Other symbols are constants. Keep original domain restrictions.'];
if id==3
    if strcmp(order,'all'),r.preview{end+1}='!All first and pure second derivatives.';
    else,r.preview{end+1}=['!Differentiate in order: ' strjoin(cellstr(order.'),', ') '.'];end
end
if ~isempty(cut) && id~=1 && ~isempty(pt)
    for j=1:numel(cut)
        if zeroVC(subs(cut(j),q,pt)),error('VC:Join','P is on a piece boundary. Check the one-sided derivatives by hand.');end
    end
end
if ~isempty(pt)
    val=atVC(f,q,pt);
    if isempty(cut),checkDomainVC(source,q,pt);end
    if ismember(id,[3,4,6,7]) && contains(char(f),{'abs(','sign('})
        for branch={'abs','sign'}
            nodes=findSymType(f,branch{1});
            for j=1:numel(nodes)
                arg=children(nodes(j));if iscell(arg),arg=arg{1};end
                if zeroVC(atVC(arg,q,pt))
                    error('VC:Smooth','An absolute value or sign changes branch at P. Check the derivative there with one-sided limits.');
                end
            end
        end
    end
else,val=f;
end
if preview,r.status='Preview';return;end
switch id
    case 1,r=valueVC(f,q,pt,val,r);
    case 2
        kk=k;
        if isempty(kk)
            kk=kAuto;
        end
        if isempty(cut),r=levelsVC(f,q,kk,r);
        else
            r.result=f-kk;r.answer={['\phi=' tx(kk)],'!Solve the level equation inside each interval in the preview. Unspecified regions have value zero.'};
            r.working={'#Restrict each piece'};
            for j=1:numel(source),r.working=[r.working {[tx(labels.values{j}) '=' tx(kk)] labels.regions{j}}];end
        end
    case 3,r=partialVC(f,q,pt,order,letter,r);
    case 4,r=gradientVC(f,q,pt,u,r);
    case 5,r=potentialVC(f,q,r);
    case 6
        r=operatorsVC(r,f,q,pt,kind,mine,mineCurl,~isempty(cut));
        r=operatorGraphsVC(r,r.field,q,pt,span);
        return
    case 7
        r=secondVC(r,f,q,pt,method,~isempty(cut));
        if ~isempty(mine),r=checkVC(mine,r);end
        r=secondGraphsVC(r,f,q,pt,span,method);
        return
end
if ~isempty(mine),r=checkVC(mine,r);end
if ~isempty(cut) || contains(char(f),{'abs(','sign(','heaviside(','piecewise('})
    r.checks{end+1}='!A formula on the smooth pieces does not establish a derivative at a corner or jump.';
end
regular=ismember(id,[2 3 5]) && isempty(cut) && wholeSpaceVC6(v{1});
r=graphsVC(r,f,q,pt,u,k,span,mode,regular);
end

function [x,rows]=optionalVC(raw,label)
x=[];rows={};
if isempty(raw),return;end
[x,source]=entryVC(raw,label);
if strcmp(label,'Your answer'),rows=[{'#Your answer'} echoVC('A',source,x)];else,rows=echoVC(label,source,x);end
end

function [x,src]=entryVC(raw,label)
% Reuse the General parser, including its allowlist and real-symbol handling.
if isempty(raw)||contains(raw,{'<','>','|','≤','≥'}),error('VC:Entry','%s needs a formula, vector or number.',label);end
src=strtrim(raw);
if contains(src,'=')
    if ~strcmp(label,'Field')||isempty(regexp(src,'^[a-zA-Z]\w*(\([xyz](?:,\s*[xyz])*\))?\s*=[^=]+$','once'))
        error('VC:Input','%s. Enter the expression on its own.',label);
    end
    src=strtrim(extractAfter(src,'='));
end
if startsWith(src,'(')&&endsWith(src,')')
    depth=cumsum((src=='(')-(src==')'));
    if any(src==',' & depth==1) && all(depth(1:end-1)>0),src=['[' src(2:end-1) ']'];end
end
if any(strcmp(label,{'P','u'})) && ~startsWith(src,'[') && contains(src,','),src=['[' src ']'];end
if ~isempty(regexp(src,'\<[a-zA-Z]\d*\s*\(','once'))
    error('VC:Times','Use * before a bracket, for example x*(y+1).')
end
if ~isempty(regexp(src,'\<(?:i|j|dirac|heaviside|delta|H)\>','once'))
    error('VC:Real','Enter a real field. Write components as [P,Q,R] instead of i, j and k.');
end
try
    a=Math3Algebra('@preview',1,{src,'Simplify','',''});
    x=a.input{1};
catch err
    error('VC:Input','%s. %s',label,err.message);
end
if ~isvector(x)||numel(x)>3
    error('VC:Input','%s. Give a scalar or a vector with two or three components.',label);
end
x=reshape(x,1,[]);
if isempty(symvar(x)) && ~realFiniteVC(x)
    error('VC:Finite','%s must be real and finite.',label);
end
end

function [f,source,cut,labels]=fieldVC(raw,id)
cut=sym([]);labels=[];
if ~contains(raw,{'<','>','|','≤','≥'}) && isempty(regexp(raw,',\s*[xyz]\s*=','once'))
    [f,source]=entryVC(raw,'Field');return
end
if id==5,error('VC:Pieces','Check each smooth region separately, then match the potentials across boundaries.');end
rows=regexp(strtrim(raw),'[\r\n;]+','split');n=numel(rows);
if n>16,error('VC:Pieces','Use up to 16 pieces.');end
source=cell(1,n);values=source;bounds=source;axisName='';
for j=1:n
    row=strtrim(rows{j});depth=cumsum(ismember(row,'([')-ismember(row,')]'));
    sep=find(depth==0 & ismember(row,',|'),1);
    if isempty(sep),error('VC:Pieces','Use x+y, -2 <= x < 1 on each line.');end
    [values{j},source{j}]=entryVC(row(1:sep-1),'Field');
    if numel(values{j})~=numel(values{1}),error('VC:Pieces','All pieces must have the same number of components.');end
    cond=row(sep:end);
    names=unique(regexp(cond,'\<[xyzt]\>','match'));
    if startsWith(cond,'|'),names={'x'};end
    if isempty(names) && contains(lower(cond),'otherwise'),names={axisName};end
    if numel(names)~=1 || strcmp(names{1},'t') || (~isempty(axisName)&&~strcmp(axisName,names{1}))
        error('VC:Pieces','Use one coordinate throughout the bounds. Pipe rows use x.');
    end
    axisName=names{1};bounds{j}=['0' regexprep(cond,['\<' axisName '\>'],'t')];
end
[intervals,defs]=FourierTransform('@timeintervals',strjoin(bounds,newline));
if id>=11,labels.bounds=defs;labels.axis=axisName;end
labels.values=values;labels.regions=regexprep(intervals,'(?<![a-zA-Z])t(?![a-zA-Z])',axisName);
a=sym(axisName);f=sym(zeros(size(values{1})));
for j=1:n
    if defs(j).other,f=values{j};end
end
for j=n:-1:1
    d=defs(j);if d.other,continue;end
    if d.lc,left=(a>=d.lo);else,left=(a>d.lo);end
    if d.rc,right=(a<=d.hi);else,right=(a<d.hi);end
    for m=1:numel(f),f(m)=piecewise(left & right,values{j}(m),f(m));end
    for b=[d.lo d.hi]
        if ~isequal(abs(b),sym(inf)),cut(end+1)=a-b;end %#ok<AGROW>
    end
end
if isempty(cut),cut=sym(1);end
end

function L=echoVC(label,src,x)
forms=Math3InputTex(src,x);L={};
if isempty(forms)
    L={'!Simplified display of the parsed expression.'};
    forms=arrayfun(@(i)tx(x(i)),1:numel(x),'UniformOutput',false);
end
if isscalar(x),L{end+1}=[label '=' forms{1}];
elseif sum(cellfun(@length,forms))<86
    L{end+1}=[label '=\left(' strjoin(forms,', ') '\right)'];
else
    for i=1:numel(x),L{end+1}=[label '_{' num2str(i) '}=' forms{i}];end %#ok<AGROW>
end
end

function str=vecSourceVC(x)
if isscalar(x),str=char(x);return;end
if ~isvector(x),error('VC:Vector','Enter one vector.');end
str=['[' strjoin(arrayfun(@char,x,'UniformOutput',false),',') ']'];
end

function checkDomainVC(src,q,p)
% Evaluate the written quotient too. Cancellation can hide a hole at P.
if ~contains(src,{'/','^-'}) || ~isempty(symvar(p)),return;end
for i=1:numel(q)
    src=regexprep(src,['(?<![a-zA-Z_])' char(q(i)) '(?![a-zA-Z_0-9])'],['(' char(p(i)) ')']);
end
try
    entryVC(src,'At P');
catch
    error('VC:Domain','Check the original domain at P, including any cancelled denominator.');
end
end

function x=atVC(x,q,p)
if isempty(p),return;end
try
    x=simplify(subs(x,q,p));
    if isempty(symvar(x)) && ~realFiniteVC(x),error('VC:Domain','Invalid value');end
    if ~isempty(regexp(char(x),'\<(Inf|NaN|undefined|infinity)\>','once')),error('VC:Domain','Nonfinite value');end
catch
    error('VC:Point','Undefined or nonreal result at P. Check the original domain and differentiability.');
end
end

function ok=realFiniteVC(x)
try
    a=double(x);ok=isreal(a)&&all(isfinite(a),'all');
catch
    ok=false;
end
end

function restoreVC(vars,old)
for j=1:numel(vars),assume(vars(j),'clear');end
if ~isempty(old),assumeAlso(old);end
end

function s=tx(x)
s=latex(x);
end

function s=vecVC(x)
if isscalar(x),s=tx(x);return;end
s=['\left(' strjoin(arrayfun(@(i)tx(x(i)),1:numel(x),'UniformOutput',false),', ') '\right)'];
end

function ok=zeroVC(x)
ok=all(isAlways(x==0,'Unknown','false'),'all');
end

function rows=resultVC(label,x)
s=vecVC(x);
if ~isscalar(x)&&length(s)>108
    rows=cell(1,numel(x));
    for j=1:numel(x),rows{j}=['{' label '}_{' num2str(j) '}=' tx(x(j))];end
else
    rows={[label '=' s]};
end
if isempty(symvar(x)) && ~zeroVC(x) && realFiniteVC(x)
    v=double(x);
    if any(abs(v-round(v))>1e-12,'all')
        parts=arrayfun(@(a)sprintf('%.6g',a),v,'UniformOutput',false);
        if isscalar(x),num=parts{1};else,num=['(' strjoin(parts,', ') ')'];end
        rows{end+1}=[label '\approx ' num];
    end
end
end

function r=valueVC(f,q,p,v,r)
r.target=v;r.result=v;tag='\phi';if ~isscalar(f),tag='\mathbf{F}';end
r.working={'#Identify the field',[tag vecVC(q) '=' vecVC(f)]};
if ~isempty(p)
    r.working=[r.working {'#Substitute the point',[vecVC(q) '=' vecVC(p)]}];
    for j=1:numel(v)
        r.working{end+1}=['\left.' tx(f(j)) '\right|_{P}=' tx(v(j))];
    end
    tag=[tag '(P)'];
end
r.answer=resultVC(tag,v);r.reuse={'Field value',v};
if isscalar(f)
    r.answer{end+1}='!Scalar field. Each position gives one value. A contour joins positions with the same value.';
    r.checks={'!Check the order of the coordinates and the original domain at the point.'};
else
    r.magnitude=simplify(sqrt(sum(v.^2)));
    r.answer=[r.answer resultVC(['\|' tag '\|'],r.magnitude)];
    r.working=[r.working {'#Length','\|\mathbf{F}\|=\sqrt{\sum_i F_i^2}',...
        ['\|\mathbf{F}\|=' rootSumVC(v) '=' tx(r.magnitude)]}];
    r.reuse(end+1,:)={'Length',r.magnitude};
    r.checks={'!Length is nonnegative. It is zero exactly when all components vanish.'};
    if zeroVC(v)
        r.answer{end+1}='!The zero vector has no direction.';
    else
        r.unit=simplify(v/r.magnitude);
        r.answer=[r.answer resultVC('\hat{\mathbf{F}}',r.unit)];
        r.answer{end+1}='!Where nonzero, the vector sets the arrow direction and its magnitude sets the length.';
        r.reuse(end+1,:)={'Unit vector',r.unit};
        r.working{end+1}='\hat{\mathbf{F}}=\mathbf{F}/\|\mathbf{F}\|';
    end
end
end

function s=rootSumVC(v)
items=arrayfun(@(i)['\left(' tx(v(i)) '\right)^2'],1:numel(v),'UniformOutput',false);
s=['\sqrt{' strjoin(items,'+') '}'];
end

function r=partialVC(f,q,p,order,name,r)
multi=strcmp(order,'all');
if multi
    first=arrayfun(@char,q,'UniformOutput',false);
    jobs=[first cellfun(@(s)[s s],first,'UniformOutput',false)];
else,jobs={order};
end
r.checks={'#Component order','!A partial derivative keeps the number and order of components. Treat all other coordinates as fixed.'};
out=sym(zeros(numel(jobs),numel(f)));r.orders=jobs;
for i=1:numel(jobs)
    job=jobs{i};z=f;lhs=name;
    if numel(job)==2,header=['#Differentiate in ' job(1) ' then ' job(2)];
    else,header=['#Differentiate in ' job];end
    r.working{end+1}=header;
    for j=1:numel(job)
        var=sym(job(j));z1=simplify(diff(z,var));
        r.working{end+1}=['!Hold ' strjoin(arrayfun(@char,q(~ismember(q,var)),'UniformOutput',false),', ') ' fixed.'];
        for m=1:numel(f)
            r.working{end+1}=['\frac{\partial}{\partial ' job(j) '}\left(' tx(z(m)) '\right)=' tx(z1(m))];
        end
        z=z1;lhs=['\partial_{' job(j) '}' lhs]; %#ok<AGROW>
    end
    if ~multi,r.derivativeField=z;r.derivativeLabel=lhs;end
    row=atVC(z,q,p);out(i,:)=row;
    if ~isempty(p)
        r.working{end+1}=[lhs '=' vecVC(z)];
        r.working{end+1}=['P=' vecVC(p)];
        lhs=[lhs '(P)']; %#ok<AGROW>
    end
    r.working{end+1}=[lhs '=' vecVC(row)];r.answer=[r.answer resultVC(lhs,row)];
    r.reuse(end+1,:)={['Partial ' job],row};
    if ~multi && ~isempty(p),r.reuse(end+1,:)={'Derivative field',z};end
    if numel(job)==2 && job(1)~=job(2)
        r.checks{end+1}='!Reversing the order agrees for continuous second partials on a neighbourhood.';
        r.checks{end+1}=['\partial_{' job(1) '}\partial_{' job(2) '}' name '=' vecVC(diff(diff(f,sym(job(2))),sym(job(1))))];
    end
end
r.result=out;if ~multi,r.target=out;end
end

function r=gradientVC(f,q,p,u,r)
[g,r.working]=gradientStepsVC(f,q);r.gradient=g;
r.answer=resultVC('\nabla\phi',g);r.reuse={'Gradient field',g};
v=atVC(g,q,p);tag='\nabla\phi';
if ~isempty(p)
    tag='\nabla\phi(P)';r.atPoint=v;
    r.working=[r.working {'#Evaluate at P',['P=' vecVC(p)]}];
    for j=1:numel(q),r.working{end+1}=['\left.' tx(g(j)) '\right|_{P}=' tx(v(j))];end
    r.working{end+1}=[tag '=' vecVC(v)];r.answer=[r.answer resultVC(tag,v)];r.reuse(end+1,:)={'Gradient at P',v};
end
r.target=v;r.result=v;mag=simplify(sqrt(sum(v.^2)));r.magnitude=mag;
r.working=[r.working {'#Maximum rate',['\|' tag '\|=' rootSumVC(v) '=' tx(mag)],...
    '!The dot product with a unit direction is greatest along the gradient and smallest opposite it.'}];
r.answer=[r.answer resultVC(['\|' tag '\|'],mag)];
r.reuse(end+1,:)={'Maximum rate',mag};
r.checks={'#Geometry','!At a regular point the gradient is perpendicular to the level set. Its magnitude is the largest rate per unit length.'};
if zeroVC(v)
    r.answer{end+1}='!Zero gradient. All first-order rates vanish if differentiable. There is no unique steepest direction.';
    r.checks{end+1}='!A stationary point can also be a saddle. Zero gradient alone cannot classify it.';
    r.ascent=[];r.descent=[];
else
    r.ascent=simplify(v/mag);r.descent=-r.ascent;
    r.working=[r.working {'#Steepest directions','\hat{\mathbf{u}}_{\rm up}=\frac{\nabla\phi}{\|\nabla\phi\|},\quad \hat{\mathbf{u}}_{\rm down}=-\hat{\mathbf{u}}_{\rm up}',...
        ['-\nabla\phi=' vecVC(-v)],['\hat{\mathbf{u}}_{\rm down}=' vecVC(r.descent)]}];
    r.answer=[r.answer {'#Unit directions for nonzero gradient'} resultVC('\hat{\mathbf{u}}_{\rm up}',r.ascent) ...
        resultVC('\hat{\mathbf{u}}_{\rm down}',r.descent) {'!The extreme signed rates are the magnitude and its negative.'}];
    r.reuse=[r.reuse;{'Unit ascent',r.ascent;'Unit descent',r.descent}];
end
if ~isempty(u)
    len=simplify(sqrt(sum(u.^2)));unit=simplify(u/len);rate=simplify(sum(v.*unit));
    r.unit=unit;r.target=rate;r.result=rate;r.rate=rate;
    terms=arrayfun(@(i)['\left(' tx(v(i)) '\right)\left(' tx(unit(i)) '\right)'],1:numel(u),'UniformOutput',false);
    r.working=[r.working {'#Project onto the direction',['\|\mathbf{u}\|=' rootSumVC(u) '=' tx(len)],...
        ['\hat{\mathbf{u}}=\frac{\mathbf{u}}{\|\mathbf{u}\|}=' vecVC(unit)],...
        ['D_{\hat{\mathbf{u}}}\phi=' tag '\cdot\hat{\mathbf{u}}'],...
        ['D_{\hat{\mathbf{u}}}\phi=' strjoin(terms,'+') '=' tx(rate)]}];
    if zeroVC(rate)
        meaning='!No first-order change along this direction.';
    elseif isAlways(rate>0,'Unknown','false'),meaning='!The field increases along u at this rate per unit length.';
    elseif isAlways(rate<0,'Unknown','false'),meaning='!The field decreases along u. The rate is signed.';
    else
        meaning='!The sign determines increase or decrease. The direction must be nonzero.';
    end
    r.answer=[resultVC('D_{\hat{\mathbf{u}}}\phi',rate) {meaning} resultVC('\hat{\mathbf{u}}',unit) r.answer];
    r.reuse=[{'Directional rate',rate;'Unit direction',unit};r.reuse];
    r.checks=[r.checks {'!A directional rate cannot exceed the gradient magnitude in absolute value.',...
        ['\left|' tx(rate) '\right|\leq ' tx(mag)]}];
end
end

function r=checkVC(mine,r)
if isempty(r.target)
    if strcmp(r.mode,'partial'),error('VC:Check','Choose one derivative to check, or clear Your selected derivative.');end
    r.checks{end+1}='!No valid target for comparison.';return
end
target=r.target;
if ~isequal(size(mine),size(target))
    error('VC:Size','Your answer needs %d component(s). For a specified direction, check the scalar rate.',numel(target));
end
if strcmp(r.mode,'potential')
    delta=simplify(jacobian(mine,r.q)-r.field);
    lines={'!Compare the gradient of your potential with the field. An additive constant disappears.',...
        ['\nabla\phi_{\rm yours}=' vecVC(jacobian(mine,r.q))]};
else
    delta=simplify(mine-target);
    lines={'!Subtract the calculated value from your answer on their common domain.'};
end
lines{end+1}=['\Delta=' vecVC(delta)];
if zeroVC(delta)
    r.status='Correct';lines{end+1}='!The symbolic difference vanishes. Keep the original domain and any restrictions.';
elseif isempty(symvar(delta))
    r.status='Inconclusive';
    if realFiniteVC(delta) && max(abs(double(delta)))<1e-8
        r.status='Numerical agreement';lines{end+1}='!Absolute difference below 1e-8. This is not exact equality.';
    elseif any(isAlways(delta~=0,'Unknown','false'),'all')
        r.status='Incorrect';lines{end+1}='!The difference is nonzero.';
    end
else
    r.status='Inconclusive';
    if any(isAlways(delta~=0,'Unknown','false'),'all'),r.status='Incorrect';end
    if isempty(setdiff(symvar([mine target r.field]),r.q)) && ~contains(char([mine target]),'piecewise(')
        for probe=[1 2 3 1;3 2 1 -2;-1 -2 -3 2;2 -1 4 0;0 2 -1 3].'
            pt=probe(1:numel(r.q)).';
            try
                z=subs([r.field mine target delta],r.q,pt);
                if realFiniteVC(z) && any(isAlways(z(end-numel(delta)+1:end)~=0,'Unknown','false'),'all')
                    r.status='Incorrect';
                    lines=[lines {'!One regular point disproves the identity.',...
                        [vecVC(r.q) '=' vecVC(sym(pt)) ',\quad\Delta=' vecVC(z(end-numel(delta)+1:end))]}];break %#ok<AGROW>
                end
            catch
                % No evidence at a singular point.
            end
        end
    end
    if strcmp(r.status,'Inconclusive'),lines{end+1}='!Check parameter restrictions and domains. No exact verdict was established.';end
end
r.checks=[{['#Your answer / ' r.status]} lines r.checks];
end

function r=potentialVC(F,q,r)
% Match components successively. Every integration leaves a function of
% all coordinates still to be matched. Verify on a common smooth branch.
n=numel(q);names='PQR';residue=sym(zeros(1,n));J=jacobian(F,q);
C='C';if ~isempty(regexp(char(F),'\<C\>','once')),C='C_{0}';end
L={'#Compatibility','!If the field is a gradient with continuous first partials, mixed derivatives must agree.'};
uncertain={};
for j=1:n-1
    for k=j+1:n
        left=J(j,k);right=J(k,j);
        L{end+1}=[names(j) '_{' tx(q(k)) '}=' tx(left) ',\quad ' ...
            names(k) '_{' tx(q(j)) '}=' tx(right)]; %#ok<AGROW>
        d=simplify(left-right);
        if zeroVC(d),continue;end
        cond=[names(j) '_{' tx(q(k)) '}-' names(k) '_{' tx(q(j)) '}=' tx(d)];
        proof={};
        if isAlways(d~=0,'Unknown','false')
            proof={'!The difference is nonzero wherever defined.'};
        elseif isempty(setdiff(symvar(F),q))
            % A single regular point can disprove a global identity.
            for probe=[1:n;-(1:n);n:-1:1].'
                u=probe.';
                try
                    v=subs([F reshape(J,1,[]) d],q,u);w=double(v);
                    if isreal(w) && all(isfinite(w)) && isAlways(v(end)~=0,'Unknown','false')
                        proof={'!At this point the difference is nonzero.',...
                            [vecVC(q) '=' vecVC(sym(u)) ',\quad\Delta=' tx(v(end))]};
                        break
                    end
                catch
                    % Singular or unevaluable point. It gives no evidence.
                end
            end
        end
        if ~isempty(proof)
            r.status='No potential';
            r.answer=[{'!No smooth potential for the whole field. Mixed partials fail to agree.',cond} proof];
            r.working=[L {cond} proof];
            r.checks={'!One failed pair rules out a smooth potential. Equality at a single point is insufficient.'};
            return
        end
        uncertain{end+1}=cond; %#ok<AGROW>
    end
end
if ~isempty(uncertain)
    r.status='Inconclusive';
    r.answer=[{'!The following differences must vanish throughout the region.'} uncertain];
    r.working=L;
    r.checks={'!Check parameters and domain restrictions. Substitute any required relations into the field and try again.'};
    return
end
if n==2
    tail={'g(y)',C};lhs={'\phi','g(y)'};der={'\phi_x','g''(y)'};
else
    tail={'g(y,z)','h(z)',C};lhs={'\phi','g(y,z)','h(z)'};der={'\phi_x','g_y','h''(z)'};
end
L{end+1}='!Matching mixed partials alone cannot rule out a hole in the domain. Construct and check the potential.';
phi=sym(0);
for k=1:n
    var=tx(q(k));a=simplify(diff(phi,q(k)));b=simplify(F(k)-a);
    if k==1
        L=[L {'#Integrate the first component',[der{1} '=' tx(b)],...
            '!Other coordinates stay fixed. A function independent of the integration variable disappears when differentiated.'}]; %#ok<AGROW>
    else
        L=[L {['#Match the ' var ' component'],...
            ['\partial_{' var '}\left(' tx(phi) '\right)=' tx(a)],...
            [der{k} '=' names(k) '-\left(' tx(a) '\right)=' tx(b)]}]; %#ok<AGROW>
    end
    line=[lhs{k} '=\int\left(' tx(b) '\right)\,d' var '+' tail{k}];
    L{end+1}=line; %#ok<AGROW>
    term=int(b,q(k));
    if contains(char(term),{'int(','piecewise(','NaN','Inf','undefined'})
        r.status='Inconclusive';r.working=L;
        r.answer={'!No single explicit antiderivative was established.',line};
        r.checks={'!Check parameter cases, singularities and the final integral in Working.'};
        return
    end
    L{end+1}=[lhs{k} '=' tx(term) '+' tail{k}]; %#ok<AGROW>
    phi=simplify(phi+term);
end
for k=1:n
    residue(k)=simplify(diff(phi,q(k))-F(k));
end
r.checks={'#Differentiate the result',['\nabla\phi-\mathbf{F}=' vecVC(residue)]};
if ~all(arrayfun(@(k)zeroVC(residue(k)),1:n))
    r.status='Inconclusive';r.working=L;
    r.answer={'!The gradient check did not establish the candidate. See Checks.'};return
end
r.result=phi;r.target=phi;r.reuse={'Potential (C = 0)',phi};
r.answer={['\phi=' tx(phi) '+' C],...
    '!On each connected region where this formula is real, smooth and single-valued, the gradient fixes the potential up to an additive constant.'};
r.working=[L {'#Combine and verify',r.answer{1},['\nabla\phi=' vecVC(F)]}];
r.checks=[r.checks {'!Retain all exclusions of the original field. Check any branch cuts before extending the potential across the whole domain.'}];
end

function r=levelsVC(f,q,k,r)
% The exact result is the zero residual on the original real domain.
% Optional rearrangements must preserve every branch of that equation.
r.result=f-k;r.reuse={'Level residual',r.result};
r.levelShape='Implicit';r.levelEmpty=false;r.center=[];r.radius2=[];
n=numel(q);kind='Level curve';if n==3,kind='Level surface';end
eq=[tx(f) '=' tx(k)];
r.answer={['#' kind],eq};
r.working={'#Fix the field value','!Vary the coordinates while keeping the scalar value fixed.',eq};
r.checks={'#Substitution','!Substitute any proposed point into the original field. It must give the chosen level and be in the domain.'};
if length(char(f))>420,return;end
[N,D]=numden(f);g=N-k*D;
if ~zeroVC(D-1)
    restriction=[tx(D) '\ne 0'];
    r.answer{end+1}=restriction;
    r.working=[r.working {'!Clear the denominator only where it is nonzero.',restriction,...
        [tx(N) '=' tx(k*D)]}];
end
if ~dependsLevelVC(g,q)
    r.levelShape='Constant';
    if zeroVC(g)
        r.answer{end+1}='!Every point in the original domain belongs to this level.';
    elseif isAlways(g~=0,'Unknown','false')
        r.levelShape='Empty';r.levelEmpty=true;
        r.answer{end+1}='!No point in the domain has this value.';
        r.working{end+1}=[tx(g) '\ne 0'];
    else
        r.answer{end+1}='!The entire domain if this equality holds, otherwise the empty set.';
    end
    return
end
% Only recognise polynomial shapes in the coordinates. Parameters may
% occur in the coefficients. Keep the implicit result for other fields.
try
    degree=double(polynomialDegree(g,q));
catch
    return
end
if ~isscalar(degree)||~ismember(degree,[1 2]),return;end
d=jacobian(g,q);
if degree==2
    a=diff(d(1),q(1))/2;
    b=simplify(d-2*a*q);
    if ~zeroVC(a) && ~dependsLevelVC(b,q)
        h=simplify(-b/(2*a));
        dist2=sum((q-h).^2);
        rad2=simplify(dist2-g/a);
        if ~dependsLevelVC(rad2,q) && ~dependsLevelVC(h,q)
            r=roundLevelVC(r,q,h,dist2,rad2,a,D);
            return
        end
    end
end
% Isolate a coordinate with a constant multiplier. Prefer a pivot
% guaranteed nonzero so no branch of a parameter family is discarded.
ix=0;
for j=n:-1:1
    if dependsLevelVC(d(j),q)||zeroVC(d(j)),continue;end
    ix=j;
    if isAlways(d(j)~=0,'Unknown','false'),break;end
end
if ix==0,return;end
v=q(ix);a=d(ix);rest=subs(g,v,0);rhs=simplify(-rest/a);
r=levelPivotVC(r,a);
if degree==1
    if n==2,r.levelShape='Line';else,r.levelShape='Plane';end
elseif n==2
    r.levelShape='Parabola';
    coef=diff(rhs,q(3-ix),2)/2;
    r=levelPivotVC(r,coef);
end
if ~strcmp(r.levelShape,'Implicit'),r.answer{end+1}=['#' r.levelShape];end
final=[tx(v) '=' tx(rhs)];
r.answer{end+1}=final;
r.working=[r.working {'#Isolate one coordinate',[tx(a*v) '=' tx(-rest)],final}];
r.reuse(end+1,:)={['Solved for ' char(v)],rhs};
if strcmp(r.levelShape,'Line')
    if ix==2
        r.answer{end+1}=['\mathrm{slope}=' tx(diff(rhs,q(1)))];
    else
        r.answer{end+1}='!Read x as a function of y. A fixed x gives a vertical line.';
    end
elseif strcmp(r.levelShape,'Parabola')
    r.working{end+1}='!One coordinate is a quadratic function of the other.';
end
end

function yes=dependsLevelVC(e,q)
yes=false;
for i=1:numel(q)
    if any(has(e,q(i)),'all'),yes=true;return;end
end
end

function r=levelPivotVC(r,a)
if isAlways(a~=0,'Unknown','false'),return;end
cond=['\mathrm{For}\quad ' tx(a) '\ne 0'];
r.answer{end+1}=cond;
r.working=[r.working {cond,'!If this factor is zero, return to the original level equation before dividing.'}];
end

function r=roundLevelVC(r,q,h,dist2,rad2,a,D)
r=levelPivotVC(r,a);r.center=h;r.radius2=rad2;
if numel(q)==2,r.levelShape='Circle';else,r.levelShape='Sphere';end
normal=[tx(dist2) '=' tx(rad2)];
r.working=[r.working {'#Complete the squares',...
    '!Divide by the common squared coefficient. Half of each linear coefficient gives its shift.',...
    [tx(sum(q.^2-2*h.*q)) '=' tx(simplify(rad2-sum(h.^2)))],normal,...
    '!The right side is the squared radius. Check its sign before taking a square root.'}];
r.answer{end+1}=normal;
if isAlways(rad2<0,'Unknown','false')
    r.levelShape='Empty';r.levelEmpty=true;
    r.answer{end+1}='!Negative squared radius. No real points on this level.';
    return
end
r.reuse(end+1,:)={'Centre',h};
if zeroVC(rad2)
    if zeroVC(subs(D,q,h))
        r.levelShape='Empty';r.levelEmpty=true;
        r.answer{end+1}='!The only candidate is excluded by the denominator.';
    else
        r.levelShape='Point';r.answer=[r.answer {'!Only the centre, provided it lies in the domain.',vecVC(h)}];
    end
    return
end
if ~isAlways(rad2>0,'Unknown','false')
    cond=[tx(rad2) '>0'];
    % 1/c > 0 and c > 0 are equivalent wherever the reciprocal exists.
    [u,v]=numden(rad2);
    if isAlways(u>0,'Unknown','false') && ~isequal(v,sym(1)),cond=[tx(v) '>0'];end
    r.answer{end+1}=['\mathrm{For}\quad ' cond];
    r.checks{end+1}='!A zero squared radius leaves only the centre if it belongs to the domain. A negative value gives no real points.';
end
r.answer=[r.answer {['#' r.levelShape],['\mathrm{Centre}\quad ' vecVC(h)],['R=' tx(sqrt(rad2))]}];
r.reuse(end+1,:)={'Radius',sqrt(rad2)};
end

function r=graphsVC(r,f,q,pt,u,k,span,mode,regular)
if nargin<9,regular=false;end
% Cartesian plots use numerical data only. Keep the symbolic answer intact.
r.graphs={};r.plot=[];
if ~all(ismember(symvar(f),q)) || ~isempty(symvar(sym([pt(:);u(:);k(:)])))
    r.checks{end+1}='!For a graph, give numerical values to parameters, the point and the direction.';
    return
end
try
    g.d=numel(q);g.s=double(span);g.p=zeros(1,g.d);
    g.showPoint=~isempty(pt);g.k=double(k);g.u=double(u(:).');
    if g.showPoint,g.p=double(pt(:).');end
    g.names=arrayfun(@(i)char(q(i)),1:g.d,'UniformOutput',false);
    g.scalar=isscalar(f);g.gradient=strcmp(mode,'gradient');
    if g.scalar
        % Use a plane containing the varying coordinate for z-only fields.
        g.axes=[1,2];
        varying=ismember(q,symvar(f));
        if g.d==3 && varying(3)
            if ~varying(2),g.axes=[1,3];elseif ~varying(1),g.axes=[2,3];end
        end
        a=g.axes(1);b=g.axes(2);
        t=linspace(-g.s,g.s,151);
        [g.X,g.Y]=meshgrid(t+g.p(a),t+g.p(b));
        xy=num2cell(g.p);xy{a}=g.X;xy{b}=g.Y;
        g.Z=sampleDrawVC(f,q,xy);
        r.graphs={'Contours of the scalar field'};
    end
    if g.gradient || ~g.scalar
        if g.gradient
            v=jacobian(f,q);g.caption='\nabla\phi';
        else
            v=f;g.caption='F';
            if startsWith(mode,'\nabla'),g.caption=mode;end
        end
        if g.gradient && g.showPoint
            g.pos=num2cell(g.p);g.vec=num2cell(double(subs(v,q,pt(:).')));
            label='Directions at the point';
        else
            n=13;if g.d==3,n=5;end
            g.pos=cell(1,g.d);g.vec=cell(1,g.d);
            coords=repmat({linspace(-g.s,g.s,n)},1,g.d);
            [g.pos{:}]=meshgrid(coords{:});
            for i=1:g.d,g.pos{i}=g.pos{i}+g.p(i);end
            for i=1:g.d,g.vec{i}=sampleDrawVC(v(i),q,g.pos);end
            label='Vector field and relative lengths';
            if g.gradient,label='Gradient field';end
        end
        r.graphs{end+1}=label;
    end
    if strcmp(mode,'derivative'),g.caption=strrep(r.derivativeLabel,'\mathbf{F}','F');end
    if g.gradient && g.showPoint && ~isempty(g.u),g.rate=double(r.rate);end
    r.plot=@(ax,index,scale)drawPageVC(ax,index,scale,g);
    r.checks{end+1}='!Graphs sample real values around the point or origin. Check domains and isolated levels algebraically.';
    if g.gradient,r.checks{end+1}='!A nonzero gradient is normal to the level set. In 3D the contour view shows only a slice.';end
catch
    r.graphs={};r.plot=[];
    r.checks{end+1}='!Plot unavailable for this expression. The symbolic result is independent of the graph.';
    return
end
if regular
    try
        r=extraFieldGraphVC(r,g,f,q,pt,span,mode);
    catch
        r.checks{end+1}='!Only the input field could be plotted in this window.';
    end
end
end

function r=extraFieldGraphVC(r,g,f,q,pt,span,mode)
% Keep the input graph when a second quantity cannot be sampled reliably.
if strcmp(mode,'partial') && isfield(r,'derivativeField')
    d=graphsVC(r,r.derivativeField,q,pt,[],[],span,'derivative');
    if isempty(d.plot),return;end
    first=r.plot;second=d.plot;
    r.graphs{2}=['Partial in ' strjoin(cellstr(r.orders{1}.'),' then ')];
    r.plot=@(ax,i,scale)drawSecondVC(ax,i,scale,first,second,1);
elseif strcmp(mode,'potential') && g.d==2 && isscalar(r.result)
    t=linspace(-span,span,151);[X,Y]=meshgrid(t);
    Z=sampleDrawVC(r.result,q,{X,Y});
    if ~all(isfinite(Z),'all')||min(Z,[],'all')==max(Z,[],'all'),return;end
    g.X=X;g.Y=Y;g.Z=Z;g.potential=true;
    r.graphs{1}='Potential contours and field';
    r.plot=@(ax,i,scale)drawPageVC(ax,i,scale,g);
elseif strcmp(mode,'levels') && g.d==3 && ~isempty(g.k)
    t=linspace(-span,span,65);[X,Y,Z]=meshgrid(t);
    val=sampleDrawVC(f,q,{X,Y,Z});
    if ~all(isfinite(val),'all')||min(val,[],'all')>=g.k||max(val,[],'all')<=g.k,return;end
    mesh=isosurface(X,Y,Z,val,g.k);
    if isempty(mesh.faces),return;end
    r.graphs={'Level curve in the slice','Level surface in 3D'};
    r.plot=@(ax,i,scale)drawLevelVC(ax,i,scale,g,mesh);
end
end

function drawLevelVC(ax,i,scale,g,mesh)
if i==1,drawPageVC(ax,1,scale,g);return;end
cla(ax,'reset');hold(ax,'on');grid(ax,'on');
ink=[.10 .18 .27];teal=[.20 .68 .62];
patch(ax,'Faces',mesh.faces,'Vertices',mesh.vertices,'FaceColor',teal,'FaceAlpha',.66,...
    'EdgeColor','none','FaceLighting','gouraud','Tag','levelSurface');
% Draw the actual intersection that the first page samples.
cut=contourc(g.X(1,:),g.Y(:,1).',g.Z,[g.k g.k]);k=1;
while k<size(cut,2)
    last=k+cut(2,k);P=zeros(3,last-k);P(g.axes,:)=cut(:,k+1:last);
    plot3(ax,P(1,:),P(2,:),P(3,:),'Color',[.88 .31 .06],'LineWidth',2,'Tag','levelSlice');
    k=last+1;
end
j=setdiff(1:3,g.axes);
note=['Orange curve at ' g.names{j} ' = 0'];
if isempty(cut),note=['No crossing detected at ' g.names{j} ' = 0'];end
set(ax,'Color','white','XColor',ink,'YColor',ink,'ZColor',ink,'FontUnits','pixels',...
    'FontSize',round(13*scale),'GridAlpha',.15,'Box','on');
view(ax,37,23);camlight(ax,'headlight');axis(ax,'padded');daspect(ax,[1 1 1]);
xlabel(ax,'x');ylabel(ax,'y');zlabel(ax,'z');
title(ax,{['\phi(x,y,z) = ' num2str(g.k,6)],note},'Color',ink,'Interpreter','tex','FontSize',round(14*scale));
hold(ax,'off');
end

function z=sampleDrawVC(e,q,points)
if isempty(symvar(e))
    z=repmat(double(e),size(points{1}));
else
    fun=matlabFunction(e,'Vars',q);
    z=double(fun(points{:}));
    if isscalar(z),z=repmat(z,size(points{1}));end
end
z(imag(z)~=0 | ~isfinite(z))=NaN;z=real(z);
end

function drawPageVC(ax,index,scale,g)
teal=[0 .39 .38];orange=[.82 .28 .04];ink=[.10 .18 .27];
cla(ax);hold(ax,'on');grid(ax,'on');
set(ax,'Color',[1 1 1],'ZColor',ink,'FontUnits','pixels','FontSize',round(13*scale),'XColor',ink,'YColor',ink,'GridAlpha',.15,'Box','on');
if g.scalar && index==1
    ids=g.axes;a=ids(1);b=ids(2);z=g.Z(isfinite(g.Z));
    caption='\phi';if ~g.gradient && isfield(g,'caption'),caption=g.caption;end
    heading=[caption ' = constant'];
    if g.d==3
        j=setdiff(1:3,ids);
        heading=[heading '   |   slice at ' g.names{j} ' = ' num2str(g.p(j),5)];
    end
    if isempty(z)
        heading='No real samples in this window';
    elseif min(z)==max(z)
        heading=strrep(heading,'constant',num2str(z(1),5));heading={heading,'Constant on the sampled domain'};
        if ~isempty(g.k) && g.k~=z(1),heading{2}='Requested level absent from this sample';end
        plot(ax,g.X(isfinite(g.Z)),g.Y(isfinite(g.Z)),'.','Color',[.83 .92 .91],'MarkerSize',3);
    elseif isempty(g.k)
        heading=strrep(heading,[caption ' = constant'],['Contours of ' caption]);
        if g.showPoint && isfinite(g.Z(76,76))
            heading=[heading '   |   ' caption '(P) = ' num2str(g.Z(76,76),5)];
        end
        % Round the contour spacing to avoid labels like 2.7272727.
        tick=(max(z)-min(z))/9;
        unit=10^floor(log10(tick));steps=unit*[1 2 2.5 5 10];
        [~,ix]=min(abs(steps-tick));tick=steps(ix);
        marks=tick*(ceil(min(z)/tick):floor(max(z)/tick));
        if numel(marks)<2,marks=linspace(min(z),max(z),5);end
        [M,H]=contour(ax,g.X,g.Y,g.Z,marks,'LineColor',[.14 .44 .57],'LineWidth',1.15);
        if ~isempty(M),clabel(M,H,'Color',ink,'FontSize',10*scale,'LabelSpacing',240);end
        if g.showPoint
            c=g.Z(76,76);
            if isfinite(c) && c>min(z) && c<max(z)
                contour(ax,g.X,g.Y,g.Z,[c,c],'LineColor',teal,'LineWidth',2);
            end
        end
    else
        heading=strrep(heading,'constant',num2str(g.k,6));
        if min(z)<g.k && g.k<max(z)
            contour(ax,g.X,g.Y,g.Z,[g.k,g.k],'LineColor',teal,'LineWidth',2);
        elseif any(z==g.k)
            hit=g.Z==g.k;plot(ax,g.X(hit),g.Y(hit),'.','Color',teal,'MarkerSize',10);
        else
            heading={heading,'No crossing detected here'};
        end
    end
    if g.showPoint && isfinite(g.Z(76,76))
        plot(ax,g.p(a),g.p(b),'o','MarkerFaceColor',orange,'MarkerEdgeColor','w','MarkerSize',8);
    end
else
    ids=1:g.d;singlePoint=g.gradient && g.showPoint;
    if g.d==3
        view(ax,35,24);
    elseif isfield(g,'potential')
        contour(ax,g.X,g.Y,g.Z,11,'LineColor',[.44 .60 .74],'LineWidth',1.1,'Tag','potentialContours');
    elseif g.gradient
        % Draw a level through the point to check orthogonality visually.
        z=g.Z(isfinite(g.Z));
        if ~isempty(z) && min(z)<max(z)
            contour(ax,g.X,g.Y,g.Z,10,'LineColor',[.73 .82 .84],'HandleVisibility','off');
            c=g.Z(76,76);
            if singlePoint && isfinite(c) && min(z)<c && c<max(z)
                contour(ax,g.X,g.Y,g.Z,[c,c],'LineColor',[.37 .49 .57],'LineWidth',1.3,'HandleVisibility','off');
            end
        end
    end
    lengths=hypot(g.vec{1},g.vec{2});
    if g.d==3,lengths=hypot(lengths,g.vec{3});end
    peak=max(lengths(isfinite(lengths)));
    if singlePoint
        heading='Directions at the point (arrows scaled)';
        if isempty(peak)
            heading='Gradient undefined at this point';
        elseif peak==0
            heading='Zero gradient, no unique steepest direction';
        else
            drawArrowsVC(ax,g.pos,g.vec,.74*g.s/peak,teal,2.4,'Ascent  \nabla\phi');
        end
        if ~isempty(g.u)
            drawArrowsVC(ax,g.pos,num2cell(g.u),.56*g.s/norm(g.u),orange,2.1,'Direction u');
            if isfinite(g.rate)
                meaning='No first-order change';
                if g.rate>0,meaning='Increasing';elseif g.rate<0,meaning='Decreasing';end
                heading={['Rate along u at P = ' num2str(g.rate,6)],[meaning '   |   arrows scaled']};
            end
        end
        if (~isempty(peak) && peak>0) || ~isempty(g.u)
            legend(ax,'show','Location','southoutside','Orientation','horizontal','Color','white','TextColor',ink);
        end
    else
        heading=[g.caption '   |   common scale for all arrows'];
        if isempty(peak)
            heading='No finite vectors in this window';
        elseif peak==0
            heading=[g.caption ' = 0 at all sampled points'];
            coords=g.pos;
            for j=ids,coords{j}=coords{j}(isfinite(lengths));end
            if g.d==3,plot3(ax,coords{:},'.','Color',teal);else,plot(ax,coords{:},'.','Color',teal);end
        else
            stride=.15;if g.d==3,stride=.4;end
            drawArrowsVC(ax,g.pos,g.vec,stride*g.s/peak,teal,1.3,'Field');
            if isfield(g,'potential')
                heading={'Contours of \phi  |  C = 0','F = \nabla\phi points uphill, normal to contours'};
            end
            g.s=g.s*(1+stride);
        end
    end
    if g.showPoint
        p=num2cell(g.p);
        if g.d==3,plot3(ax,p{:},'o','MarkerFaceColor',ink,'MarkerEdgeColor','w','HandleVisibility','off');
        else,plot(ax,p{:},'o','MarkerFaceColor',ink,'MarkerEdgeColor','w','HandleVisibility','off');end
    end
end
title(ax,heading,'Interpreter','tex','Color',ink);xlabel(ax,g.names{ids(1)},'Color',ink);ylabel(ax,g.names{ids(2)},'Color',ink);
daspect(ax,[1 1 1]);width=1.05*g.s*[-1,1];
xlim(ax,g.p(ids(1))+width);ylim(ax,g.p(ids(2))+width);
if numel(ids)==3,zlabel(ax,g.names{3},'Color',ink);zlim(ax,g.p(3)+width);end
hold(ax,'off');
end

function drawArrowsVC(ax,p,v,gain,c,lw,label)
for j=1:numel(v),v{j}=gain*v{j};end
opt={'Color',c,'LineWidth',lw,'MaxHeadSize',.45,'DisplayName',label};
if numel(p)==3,quiver3(ax,p{:},v{:},0,opt{:});
else,quiver(ax,p{:},v{:},0,opt{:});end
end

function [g,steps]=gradientStepsVC(f,q)
g=simplify(jacobian(f,q));
steps={'#Differentiate first','!Take one partial derivative per coordinate with the others held fixed.'};
items=cell(1,numel(q));
for j=1:numel(q)
    items{j}=['\phi_{' tx(q(j)) '}'];
    steps{end+1}=['\frac{\partial}{\partial ' tx(q(j)) '}\left(' tx(f) '\right)=' tx(g(j))]; %#ok<AGROW>  At most three coordinate rows.
end
steps{end+1}=['\nabla\phi=\left(' strjoin(items,', ') '\right)=' vecVC(g)];
end

function r=operatorsVC(r,input,q,pt,kind,mine,mineCurl,pieces)
% One derivative table for both operations. Do not substitute until the end.
n=numel(q);planar=n==2;atPoint=~isempty(pt);f=input;L={};
switch kind
    case 2
        [f,L]=gradientStepsVC(input,q);
        L{1}='#Build F from the potential';
    case 3
        f=simplify(cross(input,q));f=reshape(f,1,3);
        L={'#Build the velocity field','!Rotation about the origin. Take angular velocity cross position in that order.',...
            ['\Omega=' vecVC(input) ',\quad\mathbf r=(x,y,z)'],...
            '\mathbf F=\Omega\times\mathbf r=(\Omega_y z-\Omega_z y,\Omega_z x-\Omega_x z,\Omega_x y-\Omega_y x)'};
end
if kind~=1
    L=[L resultVC('\mathbf F',f)];
    if atPoint,atVC(f,q,pt);end
end
r.field=f;
% Augment planar fields by a zero component, independent of z.
[D,C,J]=firstOperatorsVC(f,q);
d=atVC(D,q,pt);c=atVC(C,q,pt);
r.divergence=D;r.curl=C;
r.result=struct('divergence',d,'curl',c);
r.reuse={'Divergence field',D;'Curl field',C;'Vector field F',f};
if planar,r.reuse(end+1,:)={'Signed curl (z)',C(3)};end
shortD='\nabla\cdot\mathbf F';shortC='\nabla\times\mathbf F';
sub='';if atPoint,sub=['\big|_{' vecVC(pt) '}'];end
r.answer=[resultVC([shortD sub],d) resultVC([shortC sub],c)];
if atPoint
    r.reuse=[r.reuse;{'Divergence at P',d;'Curl at P',c}];
end
if planar
    r.answer=[r.answer resultVC(['C_z' sub],c(3))];
end
rough=pieces || contains(char(input),{'piecewise(','abs(','sign('});
r.answer=[r.answer interpretationVC(D,C,d,c,planar,atPoint)];
if rough
    r.answer{end+1}='!Only on smooth interiors. Check joins and corners separately.';
end
L=[L {'#Divergence by the dot product','!Match each component with its own coordinate. Hold the others fixed.'}];
if planar
    L{end+1}='\nabla\cdot\mathbf F=P_x+Q_y';
else
    L{end+1}='\nabla\cdot\mathbf F=P_x+Q_y+R_z';
end
sums=cell(1,n);
for i=1:n
    L{end+1}=opDerivativeVC(i,i,f,q,J); %#ok<AGROW>  At most three coordinate rows.
    sums{i}=['\left(' tx(J(i,i)) '\right)'];
end
L=[L {['\nabla\cdot\mathbf F=' strjoin(sums,'+')]} resultVC(shortD,D)];
L=[L {'#Curl by the cross product'}];
if planar
    L=[L {'!Embed the field in xy. The third component and all z derivatives vanish.',...
        '\mathbf F=(P,Q,0),\qquad \nabla\times\mathbf F=(0,0,Q_x-P_y)'}];
    jobs=3;
else
    L=[L {'!Use the right-handed order x, y, z. The middle cofactor has a minus sign.',...
        '\nabla\times\mathbf F=\left|\begin{array}{ccc}\mathbf i&\mathbf j&\mathbf k\\ \partial_x&\partial_y&\partial_z\\ P&Q&R\end{array}\right|',...
        '=(R_y-Q_z)\mathbf i-(R_x-P_z)\mathbf j+(Q_x-P_y)\mathbf k',...
        '=(R_y-Q_z,\ P_z-R_x,\ Q_x-P_y)'}];
    jobs=1:3;
end
letters='xyz';pairs=[3 2;1 3;2 1];
for j=jobs
    a=pairs(j,1);b=pairs(j,2);
    L=[L {['#Curl along ' letters(j)],opDerivativeVC(a,b,f,q,J),opDerivativeVC(b,a,f,q,J),...
        ['C_' letters(j) '=' tx(J(a,b)) '-\left(' tx(J(b,a)) '\right)=' tx(C(j))]}]; %#ok<AGROW>
end
L=[L resultVC(shortC,C)];
if atPoint
    L=[L {'#Substitute after differentiating','D=\nabla\cdot\mathbf F,\qquad \mathbf C=\nabla\times\mathbf F',[vecVC(q) '=' vecVC(pt)],...
        ['D(P)=\left.' tx(D) '\right|_{P}=' tx(d)]}];
    for j=jobs
        L{end+1}=['C_' letters(j) '(P)=\left.' tx(C(j)) '\right|_{P}=' tx(c(j))]; %#ok<AGROW>  At most three coordinate rows.
    end
    L=[L resultVC('\mathbf C(P)',c)];
end
if ~rough || atPoint
    mag=simplify(sqrt(sum(c.^2)));r.magnitude=mag;
    r.answer=[r.answer resultVC(['\|\nabla\times\mathbf F\|' sub],mag)];
    r.reuse(end+1,:)={'Curl magnitude',mag};
    L=[L {'#Magnitude and rotation axis','\mathbf C=\nabla\times\mathbf F',...
        ['\|\mathbf C\|=' rootSumVC(c) '=' tx(mag)]}];
    if zeroVC(c)
        L{end+1}='!Zero curl gives no preferred rotation axis.';
    else
        L{end+1}='\hat{\mathbf n}=\frac{\mathbf C}{\|\mathbf C\|},\quad\mathbf C\ne\mathbf 0';
        if atPoint || isempty(intersect(symvar(c),q))
            unit=simplify(c/mag);
            L=[L resultVC('\hat{\mathbf n}',unit)];
            r.answer=[r.answer {'#Unit axis where curl is nonzero'} resultVC('\hat{\mathbf n}',unit)];
            r.reuse(end+1,:)={'Unit curl direction',unit};
        end
    end
end
if atPoint || kind~=1
    r.answer{end+1}='#Field expressions';
    if kind~=1,r.answer=[r.answer resultVC('\mathbf F',f)];end
    if atPoint,r.answer=[r.answer resultVC(shortD,D) resultVC(shortC,C)];end
end
r.working=L;
r.checks={'#Signs and scope','!Divergence adds matching derivatives. Curl subtracts crossed derivatives. Test field identities throughout the smooth domain.'};
if planar
    r.checks=[r.checks {'!Looking from positive z, positive curl means counterclockwise. Zero net outflow can coexist with rotation.','C_z=Q_x-P_y'}];
else
    r.checks{end+1}='C_y=-(R_x-P_z)=P_z-R_x';
end
if kind==2
    r.checks=[r.checks {'!For a twice continuously differentiable potential the mixed terms cancel in curl. Divergence adds the pure second partials.',...
        '\nabla\times\nabla\phi=\mathbf 0,\qquad\nabla\cdot\nabla\phi=\nabla^2\phi'}];
elseif kind==3
    r.checks=[r.checks {'!In rigid rotation the curl is twice the angular velocity. Reversing the cross product reverses its sign.',...
        '\nabla\cdot(\Omega\times\mathbf r)=0,\qquad\nabla\times(\Omega\times\mathbf r)=2\Omega'}];
end
if rough,r.checks{end+1}='!At a discontinuity use one-sided limits. These are ordinary derivatives on the smooth regions.';end
r=operatorChecksVC(r,mine,mineCurl,d,c);
end

function line=opDerivativeVC(i,j,f,q,J)
component='PQR';v=char(q(j));
line=[component(i) '_' v '=\frac{\partial}{\partial ' v '}\left(' tx(f(i)) '\right)=' tx(J(i,j))];
end

function rows=interpretationVC(D,C,d,c,planar,atPoint)
if zeroVC(D)
    div='Solenoidal on the smooth domain. There is no net local outflow.';
elseif atPoint && zeroVC(d)
    div='Zero net outflow at this point. That alone cannot establish a solenoidal field.';
elseif isAlways(d>0,'Unknown','false')
    div='Positive divergence means net outward flow (source).';
elseif isAlways(d<0,'Unknown','false')
    div='Negative divergence means net inward flow (sink).';
else
    div='Where divergence is positive there is net outflow. Negative means net inflow.';
end
if zeroVC(C)
    spin='Irrotational on the smooth domain. Zero curl alone does not settle global path independence around holes.';
elseif atPoint && zeroVC(c)
    spin='Curl vanishes at this point. That alone cannot establish an irrotational field.';
elseif planar && isAlways(c(3)>0,'Unknown','false')
    spin='Positive z curl points out of the page. Local rotation is counterclockwise.';
elseif planar && isAlways(c(3)<0,'Unknown','false')
    spin='Negative z curl points into the page. Local rotation is clockwise.';
elseif planar
    spin='Viewed from positive z, the sign of the last component sets the sense of rotation.';
else
    spin='Where curl is nonzero, its direction gives the local rotation axis by the right-hand rule.';
end
rows={['!' div],['!' spin]};
end

function r=operatorChecksVC(r,mine,mineCurl,d,c)
if isempty(mine) && isempty(mineCurl),return;end
if isscalar(mineCurl),c=c(3);end
targets={d,c};answers={mine,mineCurl};names={'divergence','curl'};
rank={'Correct','Numerical agreement','Inconclusive','Incorrect'};verdict=1;
comparison={};
for j=1:2
    if isempty(answers{j}),continue;end
    t=r;t.target=targets{j};t.checks={};
    t=checkVC(answers{j},t);
    verdict=max(verdict,find(strcmp(t.status,rank),1));
    t.checks{1}=['#Your ' names{j} ' / ' t.status];
    comparison=[comparison t.checks]; %#ok<AGROW>
end
r.status=rank{verdict};r.checks=[comparison r.checks];
end

function r=operatorGraphsVC(r,f,q,pt,span)
% Keep the VC1 field arrows and add maps of the calculated quantities.
r=graphsVC(r,f,q,pt,[],[],span,'field');
if isempty(r.plot),return;end
if contains(char(f),{'piecewise(','abs(','sign('})
    r.checks{end+1}='!Only F is plotted. Check derivatives separately at joins and corners.';
    return
end
try
    g.d=numel(q);g.s=double(span);g.p=zeros(1,g.d);g.names={'x','y','z'};
    g.showPoint=~isempty(pt);if g.showPoint,g.p=double(pt(:).');end
    g.isLap=strcmp(r.mode,'laplacian');
    ids=[1 2];slice='';curlLabel='Planar curl - local rotation about z';
    if g.d==3
        if has(r.divergence,q(3))
            if ~has(r.divergence,q(2)),ids=[1 3];elseif ~has(r.divergence,q(1)),ids=[2 3];end
        end
        j=setdiff(1:3,ids);slice=['   |   ' g.names{j} ' = ' num2str(g.p(j),5)];
        curlLabel='Curl vectors - axis of local rotation';
    end
    t=linspace(-g.s,g.s,151);x=t+g.p(ids(1));y=t+g.p(ids(2));
    pos=cell(1,g.d);[pos{ids(1)},pos{ids(2)}]=meshgrid(x,y);
    if g.d==3,pos{j}=g.p(j)*ones(size(pos{ids(1)}));end
    % A simplified derivative can be finite at a pole of the original field.
    ok=true(size(pos{1}));
    for k=1:g.d,ok=ok & isfinite(sampleDrawVC(f(k),q,pos));end
    z=sampleDrawVC(r.divergence,q,pos);z(~ok)=NaN;
    maps={z};
    if g.d==2
        % Plot the same field on each signed map with one scale for all arrows.
        ix=16:15:136;
        for k=1:2
            g.pos{k}=pos{k}(ix,ix);
        end
        for k=1:2
            g.vec{k}=sampleDrawVC(f(k),q,g.pos);
        end
        if ~g.isLap,z=sampleDrawVC(r.curl(3),q,pos);z(~ok)=NaN;maps{2}=z;end
    elseif ~g.isLap
        g.scalar=false;g.gradient=false;g.caption='\nabla \times F';
        t=linspace(-g.s,g.s,5);g.pos=cell(1,3);g.vec=cell(1,3);
        [g.pos{:}]=meshgrid(t+g.p(1),t+g.p(2),t+g.p(3));
        ok=true(size(g.pos{1}));
        for k=1:3,ok=ok & isfinite(sampleDrawVC(f(k),q,g.pos));end
        for k=1:3
            z=sampleDrawVC(r.curl(k),q,g.pos);z(~ok)=NaN;g.vec{k}=z;
        end
    end
    arrows=r.plot;
    r.plot=@(ax,i,scale)drawOperatorsVC(ax,i,scale,arrows,g,ids,x,y,maps,slice);
    r.graphs={'Vector field F','Divergence - local net outflow',curlLabel};
    if g.isLap,r.graphs={'Gradient field','Laplacian'};end
    r.checks{end+1}='!Compare the field arrows with the signed colours. Grey marks excluded samples. A zero at one point does not prove a field identity.';
catch
    r.checks{end+1}='!Only F could be sampled. Use the symbolic derivatives to check the result.';
end
end

function drawOperatorsVC(ax,i,scale,arrows,g,ids,x,y,maps,slice)
if i==1,arrows(ax,1,scale);return;end
if i==3 && g.d==3,drawPageVC(ax,1,scale,g);return;end
ink=[.10 .18 .27];z=maps{i-1};ok=isfinite(z);values=z(ok);
if i==2
    name='\nabla \cdot F';if g.isLap,name='\nabla^2 \phi';end
    key='Blue sinks   |   White zero   |   Orange sources';
    if g.isLap,key='Gradient flow   |   Blue in   |   Orange out';end
else
    name='(\nabla \times F)_z';key='Blue (clockwise)    |    Orange (counterclockwise)';
end
cla(ax);imagesc(ax,[x(1) x(end)],[y(1) y(end)],z,'AlphaData',double(ok));
set(ax,'YDir','normal','Color',[.77 .79 .81],'FontUnits','pixels',...
    'FontSize',round(13*scale),'XColor',ink,'YColor',ink,'Box','on','Layer','top');
colormap(ax,interp1([-1 0 1],[.32 .64 .91;1 1 1;.99 .55 .19],linspace(-1,1,257)));
if isempty(values)
    key='No finite samples in this slice';
else
    peak=max(abs(values));if peak==0,peak=1;end
    clim(ax,[-peak peak]);
    if min(values)==max(values)
        name=[name ' = ' num2str(values(1),6)];
        if values(1)==0
            key='Zero net outflow at the samples';
            if i==3,key='Zero local rotation at the samples';end
        elseif i==3
            if values(1)>0,key='Local spin is counterclockwise';else,key='Local spin is clockwise';end
        elseif values(1)>0
            key='Positive net outflow per unit area';
            if g.d==3,key='Positive net outflow per unit volume';end
        else
            key='Net inflow per unit area';
            if g.d==3,key='Net inflow per unit volume';end
        end
    else
        cb=colorbar(ax);cb.Color=ink;
        if min(values)<0 && max(values)>0
            hold(ax,'on');contour(ax,x,y,z,[0 0],'LineColor',ink,'LineWidth',1);hold(ax,'off');
        end
    end
end
if g.d==2
    lengths=hypot(g.vec{1},g.vec{2});peak=max(lengths(isfinite(lengths)));
    if ~isempty(peak) && peak>0
        hold(ax,'on');drawArrowsVC(ax,g.pos,g.vec,.15*g.s/peak,ink,1.2,'F');hold(ax,'off');
        if g.isLap,name=[name '   |   arrows show \nabla\phi'];else,name=[name '   |   arrows show F'];end
    end
end
if g.showPoint && ok(76,76)
    hold(ax,'on');plot(ax,g.p(ids(1)),g.p(ids(2)),'o','MarkerSize',8,...
        'MarkerFaceColor',ink,'MarkerEdgeColor','w');hold(ax,'off');
end
axis(ax,'image');xlabel(ax,g.names{ids(1)},'Color',ink);ylabel(ax,g.names{ids(2)},'Color',ink);
title(ax,{[name slice],key},'Interpreter','tex','Color',ink,'FontSize',round(11*scale));
end

function [D,C,J]=firstOperatorsVC(f,q)
n=numel(q);
J=sym(zeros(3));J(1:n,1:n)=jacobian(f,q);
D=simplify(trace(J));
C=simplify([J(3,2)-J(2,3),J(1,3)-J(3,1),J(2,1)-J(1,2)]);
end

function r=proofReportVC(method,point,guess,dim,preview)
if ~isempty(point) || ~isempty(guess) || ~ismember(lower(dim),{'','auto','3d','3d (x,y,z)'})
    error('VC:Proof','The general proof uses 3D without P or an answer check. Enter an explicit field for a calculation.');
end
r.mode='laplacian';r.inputWarning='';r.status='Preview';
r.answer={};r.working={};r.checks={};r.graphs={};r.plot=[];r.reuse=cell(0,2);
if method==3
    field='\phi(x,y,z)';r.operation='curl(grad phi)';
    tag='\nabla\times(\nabla\phi)';v=sym([0 0 0]);
    meaning='!A smooth gradient field is irrotational.';
else
    field='\mathbf F(x,y,z)=(P,Q,R)';r.operation='div(curl F)';
    tag='\nabla\cdot(\nabla\times\mathbf F)';v=sym(0);
    meaning='!A smooth curl field is solenoidal.';
end
r.preview={'#What MATLAB read','!General identity in Cartesian coordinates. No sample field is assumed.',...
    field,['!Operation - ' r.operation '. Assume continuous second partial derivatives.']};
if preview,return;end
r.result=v;r.expression=v;r.status='Calculated';
r.answer=[resultVC(tag,v) {meaning}];r.working=mixedProofVC(method);
r.checks={'#Proof check','!Prove the cancellation for arbitrary components. A single computed example only checks that example.'};
end

function L=mixedProofVC(method)
% Use the order of application in subscripts and pair each mixed derivative.
L={'#General proof','!Assume continuous second partial derivatives on the region. A subscript xy means x first, then y.',...
    'u_{xy}=\partial_y(\partial_x u)=\partial_x(\partial_y u)=u_{yx}'};
if method==3
    L=[L {'\nabla\phi=(\phi_x,\phi_y,\phi_z)',...
        '\nabla\times(\nabla\phi)=(\phi_{zy}-\phi_{yz},\ \phi_{xz}-\phi_{zx},\ \phi_{yx}-\phi_{xy})',...
        '!The two orders agree in each component.',...
        '\nabla\times(\nabla\phi)=(0,0,0)'}];
else
    L=[L {'\mathbf F=(P,Q,R),\quad\mathbf C=\nabla\times\mathbf F=(R_y-Q_z,P_z-R_x,Q_x-P_y)',...
        '\nabla\cdot\mathbf C=\partial_x(R_y-Q_z)+\partial_y(P_z-R_x)+\partial_z(Q_x-P_y)',...
        '=R_{yx}-Q_{zx}+P_{zy}-R_{xy}+Q_{xz}-P_{yz}',...
        '=(R_{yx}-R_{xy})+(Q_{xz}-Q_{zx})+(P_{zy}-P_{yz})=0',...
        '!Each pair cancels. The result is a scalar.'}];
end
end

function r=secondVC(r,f,q,pt,m,pieces)
n=numel(q);scalar=isscalar(f);
axes='xyz';coords=axes(1:n);
smoothOnly=pieces || contains(char(f),{'abs(','sign(','piecewise(','floor(','ceil(','round('});
r.checks={'#Operator order','!Read inside out. In this course grad takes a scalar and returns a vector. Div takes a vector and returns a scalar. Curl takes and returns a 3D vector.',...
    '!Work on the common smooth domain. The cancellation proofs assume continuous second partial derivatives.'};
if m<=2 || m==7
    if scalar
        tag='\nabla^2\phi';symb='\phi';
        L={'#Scalar Laplacian','!Sum the pure second partial derivatives. Treat parameters and time as fixed.'};
        [g,steps]=gradientStepsVC(f,q);
        r.gradient=g;r.reuse={'Gradient field',g};
        if m==2
            tag='\nabla\cdot(\nabla\phi)';
            L=[steps {'#Divergence of the gradient','!Differentiate each gradient component in its matching coordinate.'}];
        end
    else
        symb='\mathbf F';tag='\nabla^2\mathbf F';
        L={'#Vector Laplacian','!Use the scalar Laplacian on each Cartesian component. Preserve the component order.'};
    end
    second=arrayfun(@(i)['\partial_{' i i '}'],coords,'UniformOutput',false);
    L{end+1}=[tag '=\left(' strjoin(second,'+') '\right)' symb];
    [lap,L]=lapStepsVC(f,q,L);
    r.laplacian=lap;out=lap;titleText='Laplacian field';
    if scalar
        r.checks=[r.checks {'#Independent route',['\nabla\phi=' vecVC(g)]} resultVC('\nabla\cdot(\nabla\phi)',simplify(trace(jacobian(g,q)))) ...
            {'!For an electrostatic potential V in a uniform medium, the electric field is minus its gradient.',...
            '\mathbf E=-\nabla V,\qquad \rho=-\epsilon\nabla^2 V'}];
    else
        r.checks{end+1}='!For a second route, choose Vector identity to compute the gradient of divergence and the double curl independently.';
    end
else
    L={};
end
if m==3
    [g,L]=gradientStepsVC(f,q);
    [~,out]=firstOperatorsVC(g,q);tag='\nabla\times(\nabla\phi)';titleText='Curl of gradient';
    L=[L curlStepsVC(g,q,out,'\nabla\phi') mixedProofVC(m)];
    r.gradient=g;r.reuse={'Gradient field',g};
elseif m>=4
    [D,C,J]=firstOperatorsVC(f,q);
    r.divergence=D;r.curl=C;
    if n==2
        L=[L {'#Planar convention','!Embed F in 3D with zero third component and no z dependence. Report the two in-plane components of the double curl.'}];
    end
    if ismember(m,[5 7])
        L=[L {'#Divergence first','!Match P with x, Q with y and R with z where present.'}];
        for i=1:n,L{end+1}=opDerivativeVC(i,i,f,q,J);end %#ok<AGROW>
        G=simplify(jacobian(D,q));r.gradDiv=G;
        L=[L resultVC('D=\nabla\cdot\mathbf F',D) {'#Gradient of divergence'}];
        for i=1:n
            L{end+1}=['D_' axes(i) '=\partial_' axes(i) '\left(' tx(D) '\right)=' tx(G(i))]; %#ok<AGROW>
        end
        L=[L resultVC('\nabla D',G)];
        r.reuse(end+1,:)={'Divergence field',D};
        if m==7,r.reuse(end+1,:)={'Gradient of divergence',G};end
        if m==5,out=G;tag='\nabla(\nabla\cdot\mathbf F)';titleText='Gradient of divergence';end
    end
    if ismember(m,[4 6 7])
        L=[L curlStepsVC(f,q,C,'\mathbf F')];
        r.reuse(end+1,:)={'Curl field',C};
        xyz=[sym('x') sym('y') sym('z')];
        [divC,cc,JC]=firstOperatorsVC(C,xyz);
        if m==4
            out=divC;tag='\nabla\cdot(\nabla\times\mathbf F)';titleText='Divergence of curl';
            L=[L {'#Divergence of the curl','\mathbf C=\nabla\times\mathbf F'}];
            for i=1:3
                L{end+1}=['\partial_' axes(i) '\left(' tx(C(i)) '\right)=' tx(JC(i,i))]; %#ok<AGROW>
            end
            L=[L resultVC('\nabla\cdot\mathbf C',out) mixedProofVC(m)];
        else
            L=[L curlStepsVC(C,xyz,cc,'\mathbf C')];
            cc=cc(1:n);r.curlCurl=cc;
            if m==7,r.reuse(end+1,:)={'Double curl',cc};end
            if m==6,out=cc;tag='\nabla\times(\nabla\times\mathbf F)';titleText='Double curl';end
        end
    end
    if m==7
        r.rhs=simplify(G-cc);r.residual=simplify(lap-r.rhs);
        L=[L {'#Compare the two sides','\mathbf A=\nabla(\nabla\cdot\mathbf F)-\nabla\times(\nabla\times\mathbf F)'}];
        for i=1:n
            L{end+1}=['A_' axes(i) '=\left(' tx(G(i)) '\right)-\left(' tx(cc(i)) '\right)=' tx(r.rhs(i))]; %#ok<AGROW>
        end
        L=[L resultVC('\nabla^2\mathbf F-\mathbf A',r.residual)];
        r.checks=[{'#Vector identity'} resultVC('\nabla^2\mathbf F',lap) resultVC('\mathbf A',r.rhs) ...
            resultVC('\nabla^2\mathbf F-\mathbf A',r.residual) r.checks];
    end
end
v=atVC(out,q,pt);r.expression=out;r.target=v;r.result=v;
r.reuse=[{titleText,out};r.reuse];
r.answer=resultVC(tag,out);
if ~isempty(pt)
    r.answer=[resultVC([tag '\big|_{P}'],v) {['P=' vecVC(pt)]} r.answer];
    L=[L {'#Field before substitution'} resultVC(tag,out) {'#Substitute last',[vecVC(q) '=' vecVC(pt)]} resultVC([tag '\big|_{P}'],v)];
    r.reuse(end+1,:)={'Result at P',v};
else
    L=[L {'#Result'} resultVC(tag,out)];
end
if scalar && m<=2
    if zeroVC(out)
        meaning='!The field is harmonic throughout each open region where the field is twice continuously differentiable.';
    elseif ~isempty(pt) && zeroVC(v)
        meaning='!The pure second derivatives cancel at P. Zero here alone does not establish harmonicity on a neighbourhood.';
    elseif isAlways(v>0,'Unknown','false')
        meaning='!Positive Laplacian means net outward flow of the gradient here. This alone does not establish a minimum.';
    elseif isAlways(v<0,'Unknown','false')
        meaning='!Negative Laplacian means net inward flow of the gradient here. This alone does not establish a maximum.';
    else
        meaning='!Harmonicity requires zero throughout the region. A positive value means net outflow of the gradient, a negative value means net inflow.';
    end
elseif m==3
    meaning='!For a smooth potential, its gradient is irrotational.';
elseif m==4
    meaning='!For a smooth field, its curl is solenoidal.';
elseif m==7
    r.answer=[r.answer resultVC('\nabla(\nabla\cdot\mathbf F)-\nabla\times(\nabla\times\mathbf F)',r.rhs)];
    if zeroVC(r.residual),meaning='!Both calculations agree on the smooth domain. Checks shows the component differences.';
    else,meaning='!The symbolic comparison is inconclusive. Check the component differences and domain.';end
elseif m==5
    meaning='!The vector points toward increasing divergence wherever it is nonzero.';
elseif m==6
    meaning='!The second curl acts on the local rotation field. Compare with the gradient of divergence minus the vector Laplacian.';
else
    meaning='!The result is a vector. A zero vector throughout the region means every component is harmonic there.';
end
r.answer{end+1}=meaning;
if smoothOnly
    r.answer{end+1}='!These results apply on smooth interiors only. Check joins and corners separately.';
end
r.working=L;
end

function [lap,L]=lapStepsVC(f,q,L)
names='PQR';lap=sym(zeros(size(f)));
for k=1:numel(f)
    if isscalar(f),label='\phi';else,label=names(k);end
    if isscalar(f),L{end+1}='#Pure second derivatives';else,L{end+1}=['#Pure derivatives of ' label];end %#ok<AGROW>
    terms=cell(1,numel(q));
    for i=1:numel(q)
        a=tx(q(i));first=diff(f(k),q(i));second=simplify(diff(first,q(i)));
        terms{i}=['\left(' tx(second) '\right)'];
        L{end+1}=[label '_{' a a '}=\partial_' a '\left(' tx(first) '\right)=' tx(second)]; %#ok<AGROW>
        lap(k)=lap(k)+second;
    end
    lap(k)=simplify(lap(k));
    L{end+1}=['\nabla^2 ' label '=' strjoin(terms,'+') '=' tx(lap(k))]; %#ok<AGROW>
end
end

function L=curlStepsVC(f,q,C,label)
if numel(q)==2,f(3)=sym(0);end
if strcmp(label,'\mathbf C'),heading='#Curl of the curl';else,heading='#Take the curl';end
L={heading,['\mathbf C=\nabla\times' label]};
if strcmp(label,'\mathbf C'),L{2}='\mathbf C=\nabla\times\mathbf F';end
if strcmp(label,'\mathbf E'),L={'#Curl of E','!Hold time fixed in the spatial derivatives.'};end
if strcmp(label,'\mathbf H'),L={'#Curl of H','!Use the same spatial order for the magnetic field.'};end
pairs=[3 2;1 3;2 1];axes='xyz';
for j=1:3
    a=pairs(j,1);b=pairs(j,2);
    L{end+1}=['(\nabla\times' label ')_' axes(j) '=\partial_' axes(b) '\left(' tx(f(a)) '\right)-\partial_' axes(a) '\left(' tx(f(b)) '\right)=' tx(C(j))]; %#ok<AGROW>
end
L=[L resultVC(['\nabla\times' label],C)];
end

function r=secondGraphsVC(r,f,q,pt,span,m)
% Identities with zero output need an algebraic proof, not a plot of zeros.
if ismember(m,[3 4]),return;end
if isscalar(f)
    r=graphsVC(r,f,q,pt,[],[],span,'gradient');
    if isempty(r.plot) || contains(char(f),{'piecewise(','abs(','sign('}),return;end
    data=r;data.divergence=r.expression;
    data=operatorGraphsVC(data,r.gradient,q,pt,span);
    if numel(data.graphs)~=2,return;end
    scalarPlot=r.plot;map=data.plot;idx=numel(r.graphs);
    r.plot=@(ax,i,scale)drawSecondVC(ax,i,scale,scalarPlot,map,idx);
    r.graphs{end+1}='Laplacian of phi';
    r.checks{end+1}='!On the Laplacian map, orange means net outflow of the gradient and blue means net inflow. In 2D the arrows show the gradient.';
else
    r=graphsVC(r,f,q,pt,[],[],span,'field');
    if isempty(r.plot) || contains(char(f),{'piecewise(','abs(','sign('}),return;end
    captions={'\nabla^2 F','','','','\nabla(\nabla \cdot F)','\nabla \times (\nabla \times F)','\nabla^2 F'};
    data=graphsVC(r,r.expression,q,pt,[],[],span,captions{m});
    if isempty(data.plot),return;end
    original=r.plot;result=data.plot;
    r.plot=@(ax,i,scale)drawSecondVC(ax,i,scale,original,result,1);
    r.graphs={'Vector field F',r.operation};
    r.checks{end+1}='!Compare the directions of the original and resulting fields. Each graph scales its arrows separately.';
end
end

function drawSecondVC(ax,i,scale,first,second,count)
if i<=count,first(ax,i,scale);else,second(ax,count,scale);end
end

function s=maxwellFormVC(s)
s.lecture='VC3';
s.labels={'Electric field E','Magnetic field H','Permittivity','Permeability',...
    'Charge density rho (optional)','Current density J (optional)'};
s.pairs=3;s.heights=[46 46 32 32 32 42];s.choices=cell(1,6);
s.operatorTex='\mathbf D=\epsilon\mathbf E,\quad\mathbf B=\mu\mathbf H';
s.hint='Maxwell in differential form. Use [Fx,Fy,Fz] in x,y,z,t. Blank sources are inferred. VC7 uses integral forms. Presets replace all inputs.';
s.note=['Positive constants only. Blanks use symbolic epsilon0 and mu0. To test zero sources, enter 0 and [0,0,0]. ' ...
    'Use one smooth region at a time.'];
s.presets={'Gauss - infer sources','Wave - check free space','Faraday - changing flux'};
s.examples={{'[x^2,y,z]','[0,x,0]','','','',''},...
    {'[cos(z-t),0,0]','[0,cos(z-t),0]','1','1','0','[0,0,0]'},...
    {'[y,-x,0]','[0,0,t]','3','2','',''}};
s.demo=s.examples{1};
end

function r=maxwellVC(v,preview,s)
% Differential laws on one smooth Cartesian region of a uniform medium.
r.mode='maxwell';r.inputWarning=s.inputWarning(v);
r.status='Preview';r.result=[];r.target=[];r.answer={};r.working={};r.checks={};
r.plot=[];r.graphs={};r.reuse=cell(0,2);r.preview={'#What MATLAB read'};
q=[sym('x') sym('y') sym('z')];t=sym('t');r.q=q;
if isempty(v{3}),v{3}='epsilon0';end
if isempty(v{4}),v{4}='mu0';end
labels={'\mathbf E','\mathbf H','\epsilon','\mu','\rho','\mathbf J'};
count=[3 3 1 1 1 3];a=cell(1,6);
for k=1:6
    if k>4 && isempty(v{k}),continue;end
    if contains(v{k},{'<','>','|','≤','≥','piecewise('})
        error('VC:Smooth','Enter one smooth formula per field. Check interfaces separately.');
    end
    [a{k},src]=entryVC(v{k},s.labels{k});
    if numel(a{k})~=count(k)
        error('VC:Size','%s needs %d component(s). Use [Fx,Fy,Fz] for a vector.',s.labels{k},count(k));
    end
    r.preview=[r.preview echoVC(labels{k},src,a{k})];
end
r.field=[a{:}];
ids=unique([q t reshape(symvar(r.field),1,[])],'stable');
old=assumptions(ids);restore=onCleanup(@()restoreVC(ids,old));
for k=1:numel(ids),assume(ids(k),'real');end
for k=3:4
    c=a{k};
    if ~isempty(intersect(symvar(c),[q t])) || isAlways(c<=0,'Unknown','false')
        error('VC:Medium','%s must be a positive constant independent of x,y,z,t.',s.labels{k});
    end
    if isequal(symvar(c),c),assumeAlso(c>0);end
end
[r.E,r.H,r.epsilon,r.mu,r.rhoGiven,r.JGiven]=a{:};
r.preview{end+1}='!Uniform medium with positive permittivity and permeability. Use real, smooth fields away from interfaces and singularities.';
if isempty(r.rhoGiven),r.preview{end+1}='!Infer the required charge density.';end
if isempty(r.JGiven),r.preview{end+1}='!Infer the required current density.';end
if preview,return;end
r.D=r.epsilon*r.E;r.B=r.mu*r.H;
Dt=simplify(diff(r.D,t));Bt=simplify(diff(r.B,t));
% Share the spatial derivatives with Divergence and curl. Keep t fixed.
[divE,CE,A]=firstOperatorsVC(r.E,q);
[divH,CH,M]=firstOperatorsVC(r.H,q);
rho=simplify(r.epsilon*divE);J=simplify(CH-Dt);
divB=simplify(r.mu*divH);far=simplify(CE+Bt);
r.result=struct('rho',rho,'J',J,'divB',divB,'faraday',far);
r.reuse={'Required charge density',rho;'Required current density',J;'Electric displacement D',r.D;...
    'Magnetic flux density B',r.B;'Curl E',CE;'Curl H',CH};
r.answer=[{'#Required sources'} resultVC('\rho=\nabla\cdot\mathbf D',rho) ...
    resultVC('\mathbf J=\nabla\times\mathbf H-\partial_t\mathbf D',J) ...
    {'#Both must vanish'} resultVC('\nabla\cdot\mathbf B',divB) ...
    resultVC('\nabla\times\mathbf E+\partial_t\mathbf B',far)];
r.working=[{'#Build the fields','!Hold x,y,z fixed in the time derivatives.'} ...
    resultVC('\mathbf D=\epsilon\mathbf E',r.D) resultVC('\partial_t\mathbf D',Dt) ...
    resultVC('\mathbf B=\mu\mathbf H',r.B) resultVC('\partial_t\mathbf B',Bt) ...
    {'#Gauss laws','!Add the three matching spatial derivatives. Electric divergence gives charge density. Magnetic divergence must vanish.',...
    ['\nabla\cdot\mathbf D=' diagSumVC(r.epsilon*A) '=' tx(rho)],...
    ['\nabla\cdot\mathbf B=' diagSumVC(r.mu*M) '=' tx(divB)]} ...
    curlStepsVC(r.E,q,CE,'\mathbf E') curlStepsVC(r.H,q,CH,'\mathbf H') ...
    {'#Faraday law','!The curl of E must oppose the rate of change of B.',...
    ['\nabla\times\mathbf E+\partial_t\mathbf B=' vecVC(CE) '+' vecVC(Bt)]} ...
    resultVC('\Delta_F',far) ...
    {'#Ampere-Maxwell law','!Subtract the displacement current density to isolate the required free current density.',...
    ['\mathbf J=\nabla\times\mathbf H-\partial_t\mathbf D=' vecVC(CH) '-' vecVC(Dt)]} resultVC('\mathbf J',J)];
lhs={r.rhoGiven,divB,CE,r.JGiven};rhs={rho,sym(0),-Bt,J};
names={'Electric Gauss','Magnetic Gauss','Faraday','Ampere-Maxwell'};
tests={'\rho_{\rm given}-\nabla\cdot\mathbf D','\nabla\cdot\mathbf B',...
    '\nabla\times\mathbf E+\partial_t\mathbf B','\mathbf J_{\rm given}-(\nabla\times\mathbf H-\partial_t\mathbf D)'};
rank={'Correct','Numerical agreement','Inconclusive','Incorrect'};verdict=1;
% Include time when checking a field that varies over space and time.
active=intersect([q t],symvar(r.field),'stable');
for k=1:4
    if isempty(lhs{k})
        msg='Inferred';
    else
        test=r;test.target=rhs{k};test.checks={};
        if ~isempty(active),test.q=reshape(active,1,[]);end
        test=checkVC(lhs{k},test);msg=test.status;
        verdict=max(verdict,find(strcmp(rank,msg),1));
        test.checks{1}=['#' names{k} ' / ' msg];
        test.checks{2}=['\Delta=' tests{k}];
        r.checks=[r.checks test.checks];
    end
    r.answer{end+1}=['!' names{k} ' / ' msg];
end
r.status=rank{verdict};
if verdict==1
    r.answer{end+1}='!The fields satisfy all four laws with the sources shown on their smooth domain.';
else
    r.answer{end+1}='!Check the differences in Checks. Changing charge or current alone cannot fix magnetic Gauss or Faraday.';
end
end

function line=diagSumVC(K)
terms=arrayfun(@(i)['\left(' tx(K(i,i)) '\right)'],1:3,'UniformOutput',false);
line=strjoin(terms,'+');
end

function s=lineFormVC(s)
s.lecture='VC4';
s.labels={'Field f or [P,Q] or [P,Q,R]','Path C in travel order','Differential','From','To','Your integral (optional)'};
s.pairs=4;s.heights=[42 53 32 32 32 32];
s.operatorTex='ds=\Vert\mathbf r^{\prime}\Vert\,|dt| \qquad d\mathbf r=\mathbf r^{\prime}dt';
s.hint='ds measures length. F dot dr gives work, or circulation on a loop. Use x or t limits, blank for vertices. Presets replace all inputs.';
s.note=['Use x limits for y=x^2 or t limits for [t,t^2]. For [1,0] -> [2,3] leave limits blank. ' ...
    'Use [P,Q] for P dx + Q dy or 1 with ds for length. ' ...
    'Pieces, one per line. Field x+y, -1 <= x < 2 or x+y | -1 | 2. Path [t,t], abs(t) <= 1 includes its limits.'];
s.choices={[],[],{'ds','dx','dy','dz','F dot dr','f dr','F cross dr'},[],[],[]};
s.presets={'Arc length - helix','Scalar field - dy','Work - straight legs','Circulation - closed curve','Scalar field - ds'};
s.examples={{'1','[2*cos(t),2*sin(t),t]','ds','0','pi',''},...
    {'x-y','y=x^3','dy','-1','2',''},...
    {'[y,2*x]','[1,0] -> [2,3] -> [4,1]','F dot dr','','',''},...
    {'[-y,x]','[cos(t),sin(t)]','F dot dr','0','2*pi',''},...
    {'x^2+y','[t,2*t+1]','ds','0','2',''}};
s.demo=s.examples{1};
end

function r=lineVC(v,preview,s)
% A path and a differential define the integral. Reuse the VC field grammar.
r.mode='line';r.status='Preview';r.result=[];r.target=[];r.inputWarning=s.inputWarning(v);
r.answer={};r.working={};r.checks={};r.plot=[];r.graphs={};r.reuse=cell(0,2);
[legs,p,pathRows,kind]=linePathVC(v{2},v{4},v{5});
d=numel(legs(1).path);xyz=[sym('x') sym('y') sym('z')];q=xyz(1:d);
if isempty(v{3}),v{3}='ds';end
op=find(strcmpi(v{3},s.choices{3}),1);
if isempty(op),error('VC:Measure','Choose the differential in the question.');end
[f,fieldRows]=lineFieldVC(v{1},op,q);
if d==2 && (op==4 || op==7 || ismember(xyz(3),symvar(f)) || ~isempty(regexp(v{1},'\<z\>','once')))
    error('VC:Size','Use a 3D path for z, dz or F cross dr. Include a zero component if needed.');
end
if ismember(op,[5 7])
    if numel(f)~=d,error('VC:Size','Match the path with [P,Q] or [P,Q,R]. For a scalar field select dx, dy, dz, ds or f dr.');end
elseif ~isscalar(f)
    error('VC:Size','Use one scalar for this differential. For work choose F dot dr.');
end
if ~ismember(p,q) && ismember(p,symvar(f))
    error('VC:Path','Use spatial coordinates x,y,z in the field. The path supplies %s.',char(p));
end
[mine,mineRows]=optionalVC(v{6},'Your answer');
sz=1;if op>=6,sz=d;end
if ~isempty(mine) && numel(mine)~=sz,error('VC:Size','This integral needs %d component(s) in your answer.',sz);end
r.field=f;r.q=q;r.parameter=p;r.operation=s.choices{3}{op};r.kind=kind;
symbols={'f\,ds','f\,dx','f\,dy','f\,dz','\mathbf F\cdot d\mathbf r','f\,d\mathbf r','\mathbf F\times d\mathbf r'};
tag=['\int_C ' symbols{op}];
r.preview=[{'#What MATLAB read',tag} fieldRows pathRows mineRows ...
    {'!Real Cartesian coordinates. Keep the original domain. Use a continuous, piecewise smooth path with no singularities.'}];
if preview,return;end
ids=unique([xyz p reshape(symvar([f mine legs.path legs.a legs.b]),1,[])],'stable');
old=assumptions(ids);restore=onCleanup(@()restoreVC(ids,old));
for j=1:numel(ids),assume(ids(j),'real');end
r.status='Calculated';
total=sym(zeros(1,sz));r.working={'#Choose the differential'};
rules={'Use distance along C. For f = 1 this gives the arc length.',...
    'Use the signed change in x. A vertical leg has dx = 0.',...
    'Use the signed change in y. A horizontal leg has dy = 0.',...
    'Use the signed change in z. A leg at constant height contributes zero.',...
    'Work uses the component along the direction of travel. Match each component with its own displacement.',...
    'Weight each component of the displacement by the same scalar.',...
    'Keep the field first in the cross product. Swapping the factors reverses the sign.'};
r.working{end+1}=['!' rules{op}];
if op==5
    form='P\,dx+Q\,dy';if d==3,form=[form '+R\,dz'];end
    r.working{end+1}=['\mathbf F\cdot d\mathbf r=' form];
end
if strcmp(kind,'vertices')
    r.working=[r.working {'!Use consecutive vertices A and B on each leg.',...
        '\mathbf r(t)=A+t(B-A),\quad 0\leq t\leq 1'}];
end
count=numel(legs);sums=cell(1,count);L={};par=tx(p);
for k=1:count
    h=legs(k);a=h.a;b=h.b;path=h.path;
    A=atVC(path,p,a);B=atVC(path,p,b);
    vel=simplify(diff(path,p));
    sub=simplify(subs(f,q,path));
    lineDomainVC(path,sub,p,a,b,k);
    if k==1,first=A;end
    label=['I_{' num2str(k) '}'];
    L{end+1}=['#Path ' num2str(k)]; %#ok<AGROW>
    if strcmp(kind,'vertices')
        delta=simplify(B-A);
        L{end+1}=['\mathbf r(t)=' vecVC(A) '+t' vecVC(delta)]; %#ok<AGROW>
        if d==2 && ~zeroVC(delta)
            if zeroVC(delta(1))
                if op~=5,L{end+1}=['x=' tx(A(1)) ',\quad dx=0'];end %#ok<AGROW>
            elseif isAlways(delta(1)~=0,'Unknown','false')
                slope=simplify(delta(2)/delta(1));
                L{end+1}=['m=\frac{\Delta y}{\Delta x}=\frac{' tx(delta(2)) '}{' tx(delta(1)) '}=' tx(slope)]; %#ok<AGROW>
                L{end+1}=['y=y_A+m(x-x_A)=' tx(simplify(A(2)+slope*(q(1)-A(1))))]; %#ok<AGROW>
            end
        end
    end
    L=[L {['\mathbf r(' par ')=' vecVC(path)],...
        ['\mathbf r(' tx(a) ')=' vecVC(A) ',\quad\mathbf r(' tx(b) ')=' vecVC(B)]}]; %#ok<AGROW>
    coords='xyz';
    for j=1:d
        L{end+1}=['\frac{d' coords(j) '}{d' par '}=\frac{d}{d' par '}\left(' tx(path(j)) '\right)=' tx(vel(j))]; %#ok<AGROW>
    end
    if op==5,L=[L fixedStepsVC(path,p)];end %#ok<AGROW>
    L{end+1}=['d\mathbf r=' vecVC(vel) '\,d' par]; %#ok<AGROW>
    mark='f';if ~isscalar(f),mark='\mathbf F';end
    L=[L {['#Substitute on path ' num2str(k)]} resultVC([mark '(\mathbf r(' par '))'],sub)]; %#ok<AGROW>
    switch op
        case 1
            speed=simplify(sqrt(sum(vel.^2)));
            g=simplify(sub*speed);
            L=[L {['ds=' rootSumVC(vel) '\,|d' par '|=' tx(speed) '\,|d' par '|'],...
                ['f\,ds=' lineProductVC(sub,speed) '\,|d' par '|']}]; %#ok<AGROW>
            % Keep directed bounds even for decreasing parameters. The two
            % signs cancel for distance. Never take abs of the field itself.
            if ~isAlways(b>=a,'Unknown','false')
                g=simplify(sign(b-a)*g);
                if isAlways(a>b,'Unknown','false')
                    L{end+1}=['!Decreasing parameter. Use |d' char(p) '| = -d' char(p) ' with these bounds.']; %#ok<AGROW>
                else
                    L{end+1}='!Use sign(end - start) with the directed limits to integrate distance in either order.'; %#ok<AGROW>
                end
            end
        case {2,3,4}
            j=op-1;g=simplify(sub*vel(j));
            L{end+1}=['f\,d' coords(j) '=' lineProductVC(sub,vel(j)) '\,d' par]; %#ok<AGROW>
        case 5
            g=simplify(sum(sub.*vel));
            L{end+1}=['\mathbf F\cdot\mathbf r^{\prime}=' workProductsVC(sub,vel)]; %#ok<AGROW>
        case 6
            g=simplify(sub*vel);
            L{end+1}=['f\mathbf r^{\prime}=\left(' tx(sub) '\right)' vecVC(vel)]; %#ok<AGROW>
        case 7
            g=simplify(cross(sub,vel));
            L{end+1}=['\mathbf F\times\mathbf r^{\prime}=' vecVC(sub) '\times' vecVC(vel)]; %#ok<AGROW>
    end
    L=[L resultVC(['g(' par ')'],g)]; %#ok<AGROW>
    [val,detail]=lineIntegralVC(g,p,a,b,k);
    legs(k).integrand=g;legs(k).value=val;legs(k).velocity=vel;legs(k).along=sub;
    sums{k}=['\left(' vecVC(val) '\right)'];
    total=total+val;
    L=[L detail resultVC(label,val)]; %#ok<AGROW>
end
total=simplify(total);r.legs=legs;r.result=total;r.target=total;
r.start=first;r.finish=B;
if count>1,L=[L {'#Add the directed legs',['I=' strjoin(sums,'+')]}];end
r.working=[r.working L {'#Result'} resultVC(tag,total)];
r.answer=[resultVC(tag,total) {['A=' vecVC(first) ',\quad B=' vecVC(B)],['!' rules{op}]}];
if op==1
    rev=total;msg='Distance is independent of direction. A signed field can still have a negative integral.';
else
    rev=-total;msg='Reversing the path changes the sign, including for a scalar field with dx, dy or dz.';
end
r.reverse=rev;r.checks=[{'#Reverse the path',['!' msg]} resultVC('I_{-C}',rev)];
if zeroVC(first-B)
    r.checks{end+1}='!The path is closed. Returning to the start alone does not force the integral to vanish.';
end
if op==5
    r.checks{end+1}='!Different work on two paths with the same endpoints proves path dependence. Agreement on two paths alone is insufficient.';
end
r.reuse={'Integral',total;'Start point',first;'End point',B};
if count==1
    r.reuse=[r.reuse;{'Path',path;'Path derivative',vel;'Field along path',sub;'Integrand',g}];
else
    for j=1:count,r.reuse(end+1,:)={['Leg ' num2str(j) ' integral'],legs(j).value};end
end
if contains(char(total),'int(')
    r.status='Inconclusive';
    r.answer{end+1}='!An integral remains unevaluated. Check the setup and bounds by hand.';
elseif ~isempty(mine)
    r=checkVC(mine,r);
end
r=lineGraphsVC(r,legs,p);
end

function rows=fixedStepsVC(path,p)
% A coordinate is fixed only if it is independent of the path parameter.
xyz='xyz';fixed=cell(1,numel(path));
for j=1:numel(path)
    if ~ismember(p,symvar(path(j)))
        fixed{j}=[xyz(j) '=' tx(path(j)) '\ \Rightarrow\ d' xyz(j) '=0'];
    end
end
fixed=fixed(~cellfun('isempty',fixed));
rows={};
if ~isempty(fixed),rows={strjoin(fixed,',\\qquad ')};end
end

function txt=workProductsVC(field,velocity)
parts=cell(1,numel(field));
for j=1:numel(field),parts{j}=lineProductVC(field(j),velocity(j));end
txt=strjoin(parts,'+');
end

function txt=lineProductVC(a,b)
txt=['\left(' tx(a) '\right)\left(' tx(b) '\right)'];
end

function [f,rows]=lineFieldVC(raw,op,q)
% Accept a linear differential form directly as well as a component list.
if ~isempty(regexp(raw,'\<d[xyz]\>','once'))
    if op~=5,error('VC:Form','Choose F dot dr for a sum such as y*dx + x*dy.');end
    [u,src]=entryVC(raw,'Differential form');
    ds=[sym('dx') sym('dy') sym('dz')];vars=ds(1:numel(q));
    if ~isscalar(u) || (numel(q)==2 && has(u,ds(3)))
        error('VC:Form','Match the differentials to the coordinates of the path.');
    end
    f=simplify(jacobian(u,vars));
    if ~isempty(intersect(symvar(f),vars)) || ~zeroVC(simplify(u-sum(f.*vars)))
        error('VC:Form','Use a linear sum P*dx + Q*dy or give the field as [P,Q].');
    end
    rows=[echoVC('\omega',src,u) resultVC('\mathbf F',f)];return
end
[f,src,cut,labels]=fieldVC(raw,9);
mark='f';if ~isscalar(f),mark='\mathbf F';end
if isempty(cut)
    rows=echoVC([mark vecVC(q)],src,f);
else
    rows={};
    for k=1:numel(src)
        rows=[rows echoVC(mark,src{k},labels.values{k}) labels.regions(k)]; %#ok<AGROW>
    end
    rows{end+1}='!The field is zero outside the listed regions unless an otherwise row is given.';
end
end

function lineDomainVC(path,along,p,a,b,k)
% Catch singularities before multiplying by a vanishing differential.
if contains(char(path),{'sign(','floor(','ceil(','round(','heaviside('})
    error('VC:Path','Check for jumps in the path. Enter connected, smooth pieces separately with their t intervals.');
end
z=[path along];
if ~isempty(symvar([a b])),return;end
for c=[a (a+b)/2 b]
    try
        atVC(z,p,c);
    catch
        error('VC:Domain','Check the field and the path at %s = %s on leg %d. Use regular intervals.',char(p),char(c),k);
    end
end
if ~contains(char(z),'/') || ~all(ismember(symvar(z),p)),return;end
[~,den]=numden(z);
for j=1:numel(den)
    if ~ismember(p,symvar(den(j))),continue;end
    try
        co=sym2poly(den(j));c=roots(co);
    catch
        continue
    end
    bounds=sort(double([a b]));
    if any(imag(c)==0 & real(c)>=bounds(1) & real(c)<=bounds(2))
        error('VC:Domain','A denominator vanishes along leg %d. Check for a singularity before integrating.',k);
    end
end
end

function [v,L]=lineIntegralVC(g,p,a,b,k)
par=tx(p);v=sym(zeros(size(g)));
L={['#Integrate on path ' num2str(k)]};
for j=1:numel(g)
    u=g(j);prefix='';
    if numel(g)>1,prefix=['I_{' num2str(k) ',' num2str(j) '}='];end
    L{end+1}=[prefix '\int_{' tx(a) '}^{' tx(b) '}\left(' tx(u) '\right)\,d' par]; %#ok<AGROW>
    val=pathValueVC(u,p,a,b,k);
    v(j)=val;
    [matched,H,hi,lo]=primitiveVC(u,p,a,b,val);
    if matched
        L{end+1}=['=\left[' tx(H) '\right]_{' tx(a) '}^{' tx(b) '}']; %#ok<AGROW>
        L{end+1}=['=\left(' tx(hi) '\right)-\left(' tx(lo) '\right)=' tx(val)]; %#ok<AGROW>
    else
        L{end+1}='!Evaluated as a definite integral. Split at any changes of formula before using antiderivatives by hand.'; %#ok<AGROW>
        L{end+1}=['=' tx(val)]; %#ok<AGROW>
    end
end
end

function val=pathValueVC(u,p,a,b,k)
val=simplify(int(u,p,a,b));
if contains(char(val),{'NaN','Inf','undefined','infinity'}) || ...
        (isempty(symvar(val)) && ~contains(char(val),'int(') && ~realFiniteVC(val))
    error('VC:Integral','No real finite value on leg %d. Check the original domain and the limits.',k);
end
end

function [matched,H,hi,lo]=primitiveVC(u,p,a,b,val)
H=[];hi=[];lo=[];
% Only show endpoint subtraction when it reproduces the definite value.
matched=false;
if ~contains(char(u),{'piecewise(','sign(','floor(','ceil('})
    try
        H=int(u,p);
        if ~contains(char(H),'int(')
            hi=atVC(H,p,b);lo=atVC(H,p,a);
            matched=zeroVC(simplify(hi-lo-val));
        end
    catch
        matched=false;
    end
end
end

function [legs,par,rows,kind]=linePathVC(raw,low,high)
% Keep the supplied direction. Only straight legs use an automatic [0,1].
if isempty(raw),error('VC:Path','Enter [t,t^2], y=x^2 or a sequence of vertices.');end
raw=strrep(strrep(raw,char(8594),'->'),'->',newline);
if startsWith(raw,'[') && endsWith(raw,']') && sum(raw=='[')==1
    raw=strrep(raw,';','];['); % Also accept a matrix of vertices.
end
lines=regexp(raw,'[;\r\n]+','split');n=numel(lines);
par=sym('t');legs=struct('path',{},'a',{},'b',{});
xyz=[sym('x') sym('y') sym('z')];
if contains(raw,{'<','>','|',char(8804),char(8805)})
    if ~isempty(low)||~isempty(high),error('VC:Path','Leave both limits blank when each path piece has its own bounds.');end
    kind='pieces';[legs,rows]=piecePathVC(lines,par,xyz);return
end
if n>1
    if ~isempty(low)||~isempty(high),error('VC:Path','Leave both limits blank for vertices. Their order sets the direction.');end
    if n>17,error('VC:Path','Use at most 17 vertices at once.');end
    kind='vertices';rows={'!Join consecutive vertices by straight segments in the order entered.'};
    for k=1:n
        [v,src]=entryVC(strtrim(lines{k}),'P');
        if isscalar(v) || ~isempty(intersect(symvar(v),[xyz par])) || (k>1 && numel(v)~=numel(prev))
            error('VC:Path','Use constant vertices of matching dimension, e.g. [1,2] -> [3,0] -> [0,0].');
        end
        rows=[rows echoVC(sprintf('P_{%d}',k-1),src,v)]; %#ok<AGROW>
        if k>1
            legs(k-1)=struct('path',prev+par*(v-prev),'a',sym(0),'b',sym(1));
        end
        prev=v;
    end
    return
end
if isempty(low)||isempty(high),error('VC:Path','Enter both limits in the direction of travel. For a segment enter two vertices on separate lines.');end
graph=regexp(raw,'^([xy])\s*=\s*(.+)$','tokens','once');
if ~isempty(graph)
    kind='graph';dep=graph{1};j=1+strcmp(dep,'y');par=xyz(3-j);
    [v,src]=entryVC(graph{2},'Graph');
    if ~isscalar(v)||~isempty(intersect(symvar(v),[xyz(j) xyz(3) sym('t')]))
        error('VC:Path','Use y as a function of x or x as a function of y. For a parameter use [x(t),y(t)].');
    end
    path=[par par];path(j)=v;
    rows=[echoVC(dep,src,v) {['\mathbf r(' tx(par) ')=' vecVC(path)]}];
else
    kind='parametric';
    label=regexp(raw,'^r\s*\(\s*([A-Za-z]\w*)\s*\)\s*=','tokens','once');
    if ~isempty(label)
        par=entryVC(label{1},'Parameter');
        if ~isequal(symvar(par),par)||ismember(par,xyz)
            error('VC:Path','Use a parameter other than x, y or z, e.g. r(u)=[u,u^2].');
        end
    end
    raw=regexprep(raw,'^r\s*(?:\(\s*[A-Za-z]\w*\s*\))?\s*=\s*','');
    [path,src]=pathVectorVC(raw,xyz);
    if ~isempty(symvar(path)) && ~any(has(path,par),'all')
        error('VC:Path','The path does not contain %s. Use [t,t^2] or specify the parameter, e.g. r(u)=[u,u^2].',char(par));
    end
    rows=echoVC(['\mathbf r(' tx(par) ')'],src,path);
end
[a,sa]=entryVC(low,'Start');[b,sb]=entryVC(high,'End');
if ~isscalar(a)||~isscalar(b)||~isempty(intersect(symvar([a b]),[xyz par]))
    error('VC:Path','Both limits must be scalar constants independent of the coordinates and the path parameter.');
end
legs=struct('path',path,'a',a,'b',b);
rows=[rows echoVC([tx(par) '_{\rm start}'],sa,a) echoVC([tx(par) '_{\rm end}'],sb,b)];
end

function [path,src]=pathVectorVC(raw,xyz)
[path,src]=entryVC(strtrim(raw),'Path');
if isscalar(path)||~isempty(intersect(symvar(path),xyz))
    error('VC:Path','Use [t,t^2] or [cos(t),sin(t),t]. For a coordinate graph use y=x^2 or x=y^2.');
end
end

function [legs,rows]=piecePathVC(lines,par,xyz)
% Check neighbouring intervals and geometry. Never add a fictitious connector.
if numel(lines)>16,error('VC:Path','Use at most 16 path pieces.');end
legs=struct('path',{},'a',{},'b',{});rows={};openEnd=false;
for k=1:numel(lines)
    row=strtrim(lines{k});depth=cumsum(ismember(row,'([')-ismember(row,')]'));
    sep=find(depth==0 & ismember(row,',|'),1);
    if isempty(sep),error('VC:Path','Give each piece a path and interval, e.g. [t,0], 0 <= t < 1.');end
    [v,src]=pathVectorVC(row(1:sep-1),xyz);
    try
        [interval,d]=FourierTransform('@timeintervals',['0' row(sep:end)]);
    catch err
        error('VC:Path','Path row %d. %s',k,err.message);
    end
    if ~isscalar(d)||d.other||~realFiniteVC([d.lo d.hi])||zeroVC(d.hi-d.lo)
        error('VC:Path','Give each piece a finite interval of positive width with numerical endpoints.');
    end
    openEnd=openEnd || ~d.lc || ~d.rc;
    first=atVC(v,par,d.lo);last=atVC(v,par,d.hi);
    if k>1
        if ~zeroVC(d.lo-legs(k-1).b)||(~closed && ~d.lc)
            error('VC:Path','Use increasing consecutive intervals with no gaps or overlaps. Include each join in at least one piece.');
        end
        if numel(prev)~=numel(first)||~zeroVC(simplify(first-prev))
            error('VC:Path','Path row %d does not start where the preceding piece ends. Check both endpoints.',k);
        end
    end
    rows=[rows echoVC(sprintf('\\mathbf r_{%d}(t)',k),src,v) interval]; %#ok<AGROW>
    legs(k)=struct('path',v,'a',d.lo,'b',d.hi);
    prev=last;closed=d.rc;
end
if openEnd
    rows{end+1}='!Open ends use the limiting positions of the smooth pieces.';
end
end

function r=lineGraphsVC(r,legs,par)
% Sample each directed leg separately. Never draw a chord between legs.
n=numel(legs);d=numel(legs(1).path);g.curves=cell(1,n);g.var=char(par);
try
    for k=1:n
        h=legs(k);bounds=[h.a h.b];
        if ~isempty(symvar(bounds)) || ~all(ismember(symvar(h.path),par))
            r.checks{end+1}='!Use numerical path parameters and limits to see the direction of travel.';
            return
        end
        t=linspace(double(h.a),double(h.b),401).';p=zeros(numel(t),d);
        for j=1:d,p(:,j)=sampleDrawVC(h.path(j),par,{t});end
        step=vecnorm(diff(p),2,2);
        if any(~isfinite(p),'all') || max(step)>.2*sum(step)
            r.checks{end+1}='!The sampled path has a gap or a large jump. Check the domain or split the curve into shorter pieces.';
            return
        end
        g.curves{k}=p;
    end
catch
    r.checks{end+1}='!Path sampling unavailable. Check the parametrisation and its endpoints in Working.';
    return
end
r.graphs={'Path C and direction'};
r.checks{end+1}='!Check the start, end and direction along C. The arrows show travel along the path, not field vectors.';
g.range=sprintf('%d directed legs',n);
if n==1
    g.range=sprintf('%s = %.5g to %.5g',g.var,t(1),t(end));
    f=h.integrand;
    if isscalar(f) && t(1)~=t(end) && all(ismember(symvar(f),par)) && ...
            ~contains(char(f),{'piecewise(','sign(','floor(','ceil(','round('})
        try
            z=sampleDrawVC(f,par,{t});
            if all(isfinite(z)) && max(abs(diff(z)))<=.2*sum(abs(diff(z)))
                g.t=t;g.z=z;r.graphs{2}=['Integrand g(' g.var ')'];
                r.checks{end+1}='!The second graph shows the final integrand from Working. Read its parameter from the first limit to the last.';
            end
        catch
            % An unsampled integrand does not prevent showing the path.
        end
    end
end
[r,g]=fenceDataVC(r,g,legs,par);
[r,g]=lineSignsVC(r,g,legs,par);
r.plot=@(ax,i,scale)drawLineVC(ax,i,scale,g);
end

function [r,g]=lineSignsVC(r,g,legs,par)
% Integrate g(t) dt in travel order. For ds the solver already included
% sign(b-a) in g. Apply the sign of dt once more to read a directed strip.
if ~isscalar(r.result) || contains(char(r.result),'int('),return;end
n=numel(legs);signs=cell(1,n);labels=cell(1,n);
try
    for k=1:n
        h=legs(k);f=h.integrand;
        if ~all(ismember(symvar(f),par)),return;end
        if n==1 && isfield(g,'z')
            z=g.z;
        else
            if contains(char(f),{'piecewise(','sign(','floor(','ceil(','round('}),return;end
            t=linspace(double(h.a),double(h.b),size(g.curves{k},1)).';
            z=sampleDrawVC(f,par,{t});
            if any(~isfinite(z)) || max(abs(diff(z)))>.2*sum(abs(diff(z))),return;end
        end
        dir=sign(double(h.b-h.a));
        mid=dir*(z(1:end-1)+z(2:end))/2;
        mid(abs(mid)<=32*eps(max(abs(z))))=0;
        signs{k}=sign(mid);
        if n<=3,labels{k}=['I_{' num2str(k) '}=' tx(h.value)];end
    end
    total=tx(r.result);
    if numel(total)>54 || contains(total,'\begin'),total='';end
catch
    return
end
g.signs=signs;g.dir=dir;g.value=total;g.parts='';
if n==1
    g.bounds={tx(h.a),tx(h.b)};g.expr=tx(h.integrand);
end
if n>1 && n<=3
    label=strjoin(labels,'\\quad ');
    if numel(label)<60 && ~contains(label,'\begin'),g.parts=label;end
end
r.checks{end+1}='!Teal adds, red subtracts and grey gives zero along the path. Orange arrows show travel. Retraced pieces can overlap. Use Working for the exact totals.';
if isfield(g,'z')
    r.checks{end+1}='!Shading counts the sign of each strip including the direction of the limits. For decreasing limits, a positive g gives a negative contribution.';
end
end

function signedPathVC(ax,draw,p,signs,teal)
% Draw disjoint segments separately, even when a path changes sign twice.
colors={[.77 .16 .16],[.49 .54 .61],teal};
for j=1:3
    idx=find(signs==j-2);
    if isempty(idx),continue;end
    v=nan(3*numel(idx),size(p,2));
    v(1:3:end,:)=p(idx,:);v(2:3:end,:)=p(idx+1,:);
    a=num2cell(v,1);
    draw(ax,a{:},'Color',colors{j},'LineWidth',3.3,'Tag','directedSegment',...
        'HandleVisibility','off');
end
end

function shadeLineVC(ax,g,teal)
% Split trapezoids at interpolated zeroes. Keep the original g and axes
% when limits decrease, changing only the sign used for shading.
t=g.t;z=g.z;
i=find(sign(z(1:end-1)).*sign(z(2:end))<0);
if ~isempty(i)
    crossings=t(i)-z(i).*(t(i+1)-t(i))./(z(i+1)-z(i));
    [~,order]=sort(g.dir*[t;crossings]);
    t=[t;crossings];z=[z;zeros(size(i))];t=t(order);z=z(order);
end
for s=[1 -1]
    y=z;y(s*g.dir*y<0)=0;
    if ~any(y),continue;end
    color=teal;if s<0,color=[.77 .16 .16];end
    patch(ax,[t;flipud(t)],[y;zeros(size(y))],color,'FaceAlpha',.25,...
        'Tag','signedArea','EdgeColor','none');
end
end

function contributionTitleVC(ax,g,scale,ink,range,isPath)
key='\mathrm{Teal\ adds,\ red\ subtracts}';
if isPath,key=[key '\mathrm{,\ grey\ is\ zero}'];end
label='';if ~isempty(g.value),label=['I=' g.value];end
if isPath && isfield(g,'bounds')
    label=[g.var '=' g.bounds{1} '\to ' g.bounds{2} '\qquad ' label];
end
if isPath && ~isempty(g.parts),label=[g.parts '\qquad ' label];end
if ~isPath && ~isempty(g.value)
    label=['\int_{' g.bounds{1} '}^{' g.bounds{2} '}g(' g.var ')\,d' g.var '=' g.value];
    if numel(g.expr)<46 && ~contains(g.expr,'\begin')
        label=['g(' g.var ')=' g.expr '\qquad ' label];
    end
end
if isempty(label),label=['\mathrm{' strrep(range,' ','\ ') '}'];end
h=title(ax,{['$' label '$'],['$' key '$']},'Interpreter','latex','FontUnits','pixels',...
    'FontSize',round(16*scale),'FontWeight','normal','Color',ink);
h.Units='pixels';
if h.Extent(3)>max(235,ax.OuterPosition(3)-30)
    first=range;if ~isempty(g.value) && numel(g.value)<24,first=['$I=' g.value '$'];end
    h.String={first,'$\mathrm{Teal\ adds,\ red\ subtracts}$'};
end
end

function drawLineVC(ax,page,scale,g)
teal=[0 .39 .38];orange=[.82 .28 .04];ink=[.10 .18 .27];
cla(ax,'reset');hold(ax,'on');grid(ax,'on');
set(ax,'Color','white','XColor',ink,'YColor',ink,'ZColor',ink,'FontUnits','pixels',...
    'FontSize',round(13*scale),'GridAlpha',.15,'Box','on');
if isfield(g,'fence') && page==g.fence.page
    drawFenceVC(ax,g,scale);hold(ax,'off');return
end
if page==2
    if isfield(g,'signs'),shadeLineVC(ax,g,teal);end
    plot(ax,g.t,g.z,'Color',ink,'LineWidth',2);yline(ax,0,':','Color',ink);
    if g.t(1)>g.t(end),ax.XDir='reverse';end
    span=abs(g.t(end)-g.t(1));xlim(ax,sort(g.t([1 end])).'+[-1 1]*.04*span);
    z=[min([0;g.z(:)]) max([0;g.z(:)])];pad=.1*diff(z);if pad==0,pad=1;end
    ylim(ax,z+[-pad pad]);xlabel(ax,g.var);ylabel(ax,['g(' g.var ')']);
    if isfield(g,'signs')
        contributionTitleVC(ax,g,scale,ink,g.range,false);
    else
        title(ax,{'Integrand after substitution',g.range},'Interpreter','none','Color',ink);
    end
    hold(ax,'off');return
end
points=vertcat(g.curves{:});lo=min(points,[],1);hi=max(points,[],1);
span=max(hi-lo);if span==0,span=1;end
d=size(points,2);draw=@plot;
if d==3,draw=@plot3;view(ax,35,24);end
for k=1:numel(g.curves)
    p=g.curves{k};coords=num2cell(p,1);
    if isfield(g,'signs')
        signedPathVC(ax,draw,p,g.signs{k},teal);
    else
        draw(ax,coords{:},'Color',teal,'LineWidth',2,'HandleVisibility','off');
    end
    % Locate direction arrows by distance along the curve, even for uneven speed.
    arc=[0;cumsum(vecnorm(diff(p),2,2))];len=arc(end);
    if len<.02*span,continue;end
    keep=[true;diff(arc)>0];count=min(4,max(1,round(len/span)));
    at=((1:count).'-.5)*len/count;half=min(.07*span,.2*len/count);
    tail=interp1(arc(keep),p(keep,:),at-half);
    tip=interp1(arc(keep),p(keep,:),at+half);
    if d==3
        drawArrowsVC(ax,num2cell(tail,1),num2cell(tip-tail,1),1,orange,2.1,'Direction');
    else
        % A filled arrow stays legible at laptop scale. Keep it on the curve.
        center=interp1(arc(keep),p(keep,:),at);
        for j=1:count
            u=tip(j,:)-tail(j,:);if norm(u)==0,continue;end
            u=u/norm(u);normal=[-u(2) u(1)];sz=min(.022*span,.35*half);
            tri=center(j,:)+sz*[1.3*u;-u+.8*normal;-u-.8*normal];
            patch(ax,tri(:,1),tri(:,2),orange,'EdgeColor','w','LineWidth',.6,'HandleVisibility','off');
        end
    end
end
marks={'o','s'};names={'Start','End'};colors={ink,orange};ends=points([1 end],:);
if norm(ends(1,:)-ends(2,:))<1e-10*span,names={'Start and end'};end
for j=1:numel(names)
    at=num2cell(ends(j,:));
    handles(j)=draw(ax,at{:},marks{j},'MarkerFaceColor',colors{j},'MarkerEdgeColor','w',...
        'MarkerSize',9,'DisplayName',names{j}); %#ok<AGROW>
end
legend(ax,handles,'Location','southoutside','Orientation','horizontal','TextColor',ink,'Color','white');
daspect(ax,[1 1 1]);lo=lo-.12*span;hi=hi+.12*span;
xlim(ax,[lo(1) hi(1)]);ylim(ax,[lo(2) hi(2)]);xlabel(ax,'x');ylabel(ax,'y');
if d==3,zlim(ax,[lo(3) hi(3)]);zlabel(ax,'z');end
if isfield(g,'signs')
    contributionTitleVC(ax,g,scale,ink,g.range,true);
else
    title(ax,{['Path C   |   r(' g.var ')'],g.range},'Interpreter','none','Color',ink);
end
hold(ax,'off');
end

function [r,g]=fenceDataVC(r,g,legs,par)
% A height over a planar path. Never use the weighted integrand as height.
n=numel(legs);f.z=cell(1,n);f.measure=r.operation;
c=find(strcmp(f.measure,{'dx','dy','ds'}),1); % projected coordinate, or 3 for ds
if isempty(c) || numel(r.q)~=2,return;end
f.coord=c;
for k=1:n
    h=legs(k);height=h.along;
    if ~all(ismember(symvar(height),par))
        r.checks{end+1}='!Use numerical field parameters for the 3D fence.';
        return
    end
    u=linspace(double(h.a),double(h.b),size(g.curves{k},1)).';
    try
        z=sampleDrawVC(height,par,{u});
    catch
        z=NaN;
    end
    if numel(z)~=numel(u) || any(~isfinite(z)) || max(abs(diff(z)))>.2*sum(abs(diff(z)))
        r.checks{end+1}='!Fence unavailable. Check for jumps or singularities, or split the path at field changes.';
        return
    end
    f.z{k}=z(:);
end
% Keep the same parameter on the wall, even if the projection folds back.
v=tx(par);f.field=tx(r.field);
f.path=['\mathbf r(' v ')'];
if n==1
    h=legs(1);
    if strcmp(r.kind,'graph')
        if strcmp(g.var,'x'),f.path=['y=' tx(h.path(2))];else,f.path=['x=' tx(h.path(1))];end
    else
        f.path=[f.path '=' vecVC(h.path)];
    end
else
    f.path=[num2str(n) '\ \mathrm{legs}'];
end
f.form=['\int_C f\,' f.measure];f.value=tx(r.result);
if c<3
    coords='xy';active=coords(c);fixed=coords(3-c);
    f.wall=[active 'z wall (' fixed ' = 0)'];
    f.side=['(' active ',z)=(' active ',f(x,y))'];
    f.projection=['(' active ',z)'];
    if n==1
        f.projection=[f.projection '=' vecVC([h.path(c) h.along])];
    else
        f.projection=[f.projection '=(' active '(' v '),f(\mathbf r(' v ')))'];
    end
    label=['3D fence and ' active 'z projection'];
    info=['Green is the projection onto ' active 'z. Each strip uses signed ' f.measure ...
        '. Backtracking can cancel, even when projected areas overlap.'];
else
    label='3D fence along C';
    info='Use the curved fence itself. Each strip uses distance ds, so reversing the path has no effect.';
end
r.graphs{end+1}=label;f.page=numel(r.graphs);g.fence=f;
r.checks=[r.checks {'#3D fence','!Blue is the path C. Orange shows height z = f(x,y), not the integrand g. Drag the 3D plot to rotate it.',...
    ['!' info ' Heights below z = 0 count negatively.']}];
end

function drawFenceVC(ax,g,scale)
f=g.fence;c=f.coord;
blue=[.09 .33 .72];orange=[.79 .31 .045];green=[0 .45 .37];ink=[.10 .18 .27];
set(ax,'Box','off','Projection','orthographic','SortMethod','depth');
P=vertcat(g.curves{:});Z=vertcat(f.z{:});
lo=min(P,[],1);hi=max(P,[],1);
if c<3
    j=3-c;lo(j)=min(lo(j),0);hi(j)=max(hi(j),0);
end
span=max(hi-lo);if span==0,span=1;end
bottom=min([0;Z]);top=max([0;Z]);dz=top-bottom;if dz==0,dz=1;end
% Independent strips on each leg. Dashed rays project parallel to one axis.
for k=1:numel(g.curves)
    p=g.curves{k};z=f.z{k};x=p(:,1);y=p(:,2);
    if c<3
        w=p;w(:,j)=0;
        wall=verticalStripVC(ax,w,z,green,[.25 .78 .65],.42);
        idx=round(linspace(1,numel(z),max(2,ceil(5/numel(g.curves)))));
        for m=idx
            plot3(ax,[x(m) w(m,1)],[y(m) w(m,2)],[z(m) z(m)],'--','Color',green,'LineWidth',1);
        end
    end
    edge=verticalStripVC(ax,p,z,orange,[1 .59 .22],.61);
    base=plot3(ax,x,y,zeros(size(x)),'Color',blue,'LineWidth',2.5);
end
names={'Path C','Fence height'};handles=[base edge];
if c<3,names{3}=f.wall;handles(3)=wall;end
legend(ax,handles,names,'Location','southoutside','Orientation','horizontal',...
    'TextColor',ink,'Color','white','Box','off','AutoUpdate','off',...
    'FontSize',round(10*scale));
lo=lo-.07*span;hi=hi+.07*span;
xlim(ax,[lo(1) hi(1)]);ylim(ax,[lo(2) hi(2)]);zlim(ax,[bottom-.04*dz top+.07*dz]);
pbaspect(ax,[max(hi-lo,.27*span) .86*span]);
% Keep the selected wall behind the curve. Use the wider of the two
% oblique views so a diagonal path is not seen edge-on.
if c==1
    angles=[37 -37];if mean(P(:,2))>=0,angles=[143 -143];end
else
    angles=[53 127];if mean(P(:,1))<0,angles=-angles;end
end
screen=(P-mean(P,1))*[cosd(angles);sind(angles)];
[~,best]=max(sum(screen.^2,1));az=angles(best);
view(ax,az,23);
xlabel(ax,'x');ylabel(ax,'y');zlabel(ax,'z = f(x,y)');
fenceTitleVC(ax,f,scale,ink);
end

function edge=verticalStripVC(ax,p,z,lineColor,fillColor,opacity)
x=p(:,1).';y=p(:,2).';z=z(:).';
surf(ax,[x;x],[y;y],[zeros(size(z));z],'FaceColor',fillColor,...
    'EdgeColor','none','FaceAlpha',opacity);
ix=round(linspace(1,numel(z),11));
plot3(ax,[x(ix);x(ix)],[y(ix);y(ix)],[zeros(size(ix));z(ix)],...
    'Color',.55*lineColor+.45,'LineWidth',.6);
edge=plot3(ax,x,y,z,'Color',lineColor,'LineWidth',2.3);
end

function fenceTitleVC(ax,f,scale,ink)
% Keep long formulas in Answer / Working rather than clipping the plot.
field='z=f(x,y)';path='C';val=f.form;
if f.coord<3
    side=f.projection;
    if contains(side,'\begin') || numel(side)>180,side=f.side;end
else
    side='ds=\sqrt{dx^2+dy^2}';
end
if ~contains(f.field,'\begin')&&numel(f.field)<180,field=[field '=' f.field];end
if ~contains(f.path,'\begin')&&numel(f.path)<180,path=['C:\ ' f.path];end
if ~contains(f.value,'\begin')&&numel(f.value)<140,val=[val '=' f.value];end
make=@(a,b)['$' a '\qquad ' b '$'];
sz=round(16*scale);
h=title(ax,{make(path,field),make(side,val)},'Interpreter','latex','FontUnits','pixels',...
    'FontSize',sz,'Color',ink,'FontWeight','normal');
% Extent is in the text object's units. Measure after assigning the strings.
h.Units='pixels';limit=max(275,ax.OuterPosition(3)-30);
if h.Extent(3)>limit
    if f.coord<3,side=f.side;end
    h.String={make(path,field),make(side,f.form)};
    if h.Extent(3)>limit,h.String={make('z=f(x,y)',f.form)};end
end
end

function s=endpointsFormVC(s)
s.lecture='VC5';
s.labels={'Field F, differential form or potential phi','Start A','End B','Your work (optional)','Domain and potential'};
s.heights=[63 35 35 33 32];s.pairs=2;
s.choices={[],[],[],[],{'Automatic','Verified on path'}};
s.operatorTex='\mathbf F=\nabla\phi\quad\Rightarrow\quad W=\phi(B)-\phi(A)';
s.hint='Gradient theorem (fundamental theorem for line integrals). For F = grad phi, work is phi(B) - phi(A). Presets replace all inputs.';
s.note='Enter [P,Q], [P,Q,R], P*dx+Q*dy or a scalar phi. For a given path use Line integrals. Use [x,y] or [x,y,z] for both points. Set B = A for a loop. Choose Verified on path only after checking one smooth potential on the entire route.';
s.presets={'Recover phi and find work','Given potential - 3D','Work - differential form','Closed loop - potential','Test path independence'};
s.examples={{'[2*x+3*y,3*x+4*y]','[-1,1]','[2,3]','','Automatic'},...
    {'x*z+sin(y)+z^2','[0,pi/2,1]','[2,0,-1]','','Automatic'},...
    {'(2*x-y)*dx+(2*y-x)*dy','[1,-1]','[0,2]','','Automatic'},...
    {'[exp(x)*cos(y),-exp(x)*sin(y)]','[0,1]','[0,1]','','Automatic'},...
    {'[y,-2*x]','[0,1]','[2,-1]','','Automatic'}};
s.demo=s.examples{1};
end

function r=endpointsVC(v,preview,s)
% The fundamental theorem uses a potential on the whole path. Never
% infer a global potential from zero curl or two regular endpoints alone.
r.mode='endpoints';r.status='Preview';r.result=[];r.target=[];r.phi=[];r.reverse=[];
r.inputWarning=s.inputWarning(v);r.reuse=cell(0,2);r.answer={};r.working={};
r.graphs={};r.plot=[];r.checks={};
xyz=[sym('x') sym('y') sym('z')];
[A,aRows]=optionalVC(v{2},'A');[B,bRows]=optionalVC(v{3},'B');
n=numel(A);
if ~ismember(n,[2 3])||numel(B)~=n||~isempty(intersect(symvar(sym([A B])),xyz))
    error('VC:Endpoints','Use two constant points of equal dimension, e.g. [1,2] and [-3,4]. For a loop set B = A.');
end
q=xyz(1:n);r.q=q;r.start=A;r.finish=B;
[mine,mineRows]=optionalVC(v{4},'Your answer');
if ~isempty(mine) && (~isscalar(mine)||~isempty(intersect(symvar(mine),xyz)))
    error('VC:Work','Work is one scalar. Substitute the endpoint coordinates before checking.');
end
if isempty(v{5}),v{5}=s.choices{5}{1};end
choice=find(strcmpi(v{5},s.choices{5}),1);
if isempty(choice),error('VC:Domain','Choose Automatic or Verified on path.');end
raw=v{1};r.domain=s.choices{5}{choice};
if contains(raw,{'<','>','|','≤','≥'})
    error('VC:Pieces','Check the smooth pieces and their joins first. For direct integration use Line integrals.');
end
if n==2 && ~isempty(regexp(raw,'\<z\>','once'))
    error('VC:Size','Use 3D points for a field containing z.');
end
if ~isempty(regexp(raw,'\<d[xyz]\>','once'))
    [input,rows]=lineFieldVC(raw,5,q);src=raw;
else
    [input,src]=entryVC(raw,'Field');
    label='\mathbf F';if isscalar(input),label='\phi';end
    rows=echoVC([label vecVC(q)],src,input);
end
if ~isscalar(input) && numel(input)~=n,error('VC:Size','Match the field components to the endpoint dimension.');end
r.givenPotential=isscalar(input);
r.preview=[{'#What MATLAB read'} rows aRows bRows mineRows ...
    {['!Domain - ' r.domain '. Real Cartesian coordinates. Keep the original exclusions.']}];
if r.givenPotential
    r.preview{end+1}='!Scalar input is a potential. Use F = grad phi. For a scalar integral with ds choose Line integrals.';
else
    r.preview{end+1}='!Test F and recover a potential before using the endpoints.';
end
if preview,return;end
ids=unique([xyz reshape(symvar([input A B mine]),1,[])],'stable');
old=assumptions(ids);restore=onCleanup(@()restoreVC(ids,old));
for j=1:numel(ids),assume(ids(j),'real');end
r.status='Calculated';
if r.givenPotential
    phi=input;F=simplify(jacobian(phi,q));r.field=F;
    L={'#Differentiate the given potential',['\phi=' tx(phi)]};
    for j=1:n
        L{end+1}=['\frac{\partial\phi}{\partial ' tx(q(j)) '}=' tx(F(j))]; %#ok<AGROW>
    end
    r.working=[L resultVC('\mathbf F=\nabla\phi',F)];
    r.checks={'!A differentiable, single-valued potential on the region establishes path independence there.'};
else
    F=input;r.field=F;
    % Share the VC1 mixed-partial test, successive integrations and residual.
    r=potentialVC(F,q,r);
    if isempty(r.result)
        r.answer{end+1}='!Endpoint work is not justified. Use Line integrals with a specified path.';
        return
    end
    phi=r.result;r.result=[];r.target=[];
end
r.phi=phi;
r.reuse={'Vector field',F;'Potential',phi};
% Keep a typed denominator even if the symbolic engine cancelled it.
pts={A,B};tags='AB';
for j=1:2
    try
        checkDomainVC(src,q,pts{j});
        atVC([input F],q,pts{j});
    catch
        error('VC:Endpoint','Check %s. The original expression or its gradient is undefined there.',tags(j));
    end
end
safe=wholeSpaceVC(src) && wholeSpaceVC(char(phi));
r.wholeSpace=safe;
r.checks=[r.checks {'#Domain and path independence',...
    '!For a C1 field on an open simply connected region, zero curl is sufficient. A hole calls for a separate argument.'}];
if ~safe && choice==1
    r.status='Check domain';
    r.answer={'!Endpoint work withheld. A common smooth branch has not been established.',...
        ['\phi_{\rm candidate}=' tx(phi)],...
        '!Check the original field and this potential along the entire path. Endpoints alone cannot exclude a singularity or branch cut.'};
    r.working=[r.working {'#Check the domain before subtracting',...
        '!Use Verified on path only if this potential is single-valued, differentiable and has gradient F on a region containing the route.'}];
    r.checks{end+1}='!Even a loop can have nonzero circulation around a hole. Consider direct integration.';
    return
end
try
    va=atVC(phi,q,A);vb=atVC(phi,q,B);
catch
    r.status='Check domain';
    r.answer={'!The potential is not finite and real at both endpoints. Try another branch or integrate along the path.'};
    return
end
if safe
    reason='!The formulas are smooth on all real coordinate space. A verified gradient makes the field conservative.';
else
    reason='!Conditional on your check of one smooth, single-valued potential on a region containing the path. Stay on that branch.';
end
W=simplify(vb-va);r.result=W;r.target=W;r.reverse=-W;r.values=[va vb];
r.reuse=[{'Work',W};r.reuse;{'Potential at A',va;'Potential at B',vb}];
r.answer=[resultVC('W=\phi(B)-\phi(A)',W) {reason} resultVC('\phi',phi) ...
    resultVC('\phi(A)',va) resultVC('\phi(B)',vb) resultVC('\mathbf F',F)];
if ~r.givenPotential
    r.answer{end+1}='!Values use C = 0. Any common additive constant cancels.';
end
r.working=[r.working {'#Fundamental theorem of line integrals',reason,...
    '\mathbf F=\nabla\phi,\qquad \mathbf r(a)=A,\quad\mathbf r(b)=B',...
    '\mathbf F(\mathbf r(t))\cdot\mathbf r^{\prime}(t)=\frac{d}{dt}\phi(\mathbf r(t))',...
    '\int_C\mathbf F\cdot d\mathbf r=[\phi(\mathbf r(t))]_a^b=\phi(B)-\phi(A)',...
    '!Only the endpoints remain. Every piecewise smooth path in the same region gives the same work.',...
    '#Evaluate in travel order',['\phi' vecVC(q) '=' tx(phi)]} ...
    resultVC(['\phi(A)=\phi' vecVC(A)],va) resultVC(['\phi(B)=\phi' vecVC(B)],vb) ...
    {['W=\left(' tx(vb) '\right)-\left(' tx(va) '\right)']} resultVC('W',W)];
if zeroVC(B-A)
    r.answer{end+1}='!Closed loop. The potential at the finish equals the potential at the start.';
    r.working{end+1}='\oint_C\mathbf F\cdot d\mathbf r=\phi(A)-\phi(A)=0';
end
r.checks=[r.checks {'#Reverse, compare or close the path'} resultVC('W_{B\to A}',-W) ...
    {'\int_{C_1}\mathbf F\cdot d\mathbf r=\int_{C_2}\mathbf F\cdot d\mathbf r=\phi(B)-\phi(A)',...
    '\oint_C\mathbf F\cdot d\mathbf r=\phi(A)-\phi(A)=0',...
    '!For a direct check, copy Vector field into Line integrals and use F dot dr. Two matching paths alone do not prove independence.'}];
if ~isempty(mine),r=checkVC(mine,r);end
if safe,r=endpointGraphsVC(r);end
end

function ok=wholeSpaceVC(src)
% Sufficient, deliberately conservative syntax test. Never cancel factors
% before testing. Numeric literal divisors and integer powers are fine.
u=regexprep(src,'\s','');
fn=regexp(u,'([A-Za-z]\w*)\(','tokens');
smooth={'sin','cos','exp','sinh','cosh','tanh','atan','arctan','asinh','erf','erfc'};
ok=all(cellfun(@(v)any(strcmp(v{1},smooth)),fn));
if ~ok,return;end
u=regexprep(u,'\^(?:\(\+?\d+\)|\d+(?![\w.]))','');
% A remaining power may have a fractional, negative or symbolic exponent.
if contains(u,'^'),ok=false;return;end
u=regexprep(u,'/(?:[1-9]\d*)(?![\w.\^])','');
ok=~contains(u,'/');
end

function r=endpointGraphsVC(r)
% Illustrations only. No path is inferred from two endpoints. Do not plot
% sample routes on a restricted domain or substitute invented constants.
if ~isempty(symvar([r.start r.finish])) || ~all(ismember(symvar(r.phi),r.q))
    r.checks{end+1}='!Use numerical endpoints and parameter values to see sample routes.';return
end
try
    A=double(r.start);B=double(r.finish);D=B-A;
    g.dim=numel(A);g.t=linspace(0,1,241).';g.loop=zeroVC(r.finish-r.start);
    if g.loop
        first=zeros(size(A));first(1)=1;second=zeros(size(A));second(2)=1;
        a=2*pi*g.t;
        g.p={A+(1-cos(a))*first+sin(a)*second,A-(1-cos(a))*first+sin(a)*second};
    else
        if norm(D)==0 || ~isfinite(norm(D)),return;end
        % A perpendicular in either dimension. Use the least aligned axis.
        [~,i]=min(abs(D));e=zeros(size(A));e(i)=1;unit=D/norm(D);
        normal=e-dot(e,unit)*unit;normal=normal/norm(normal);
        straight=A+g.t*D;
        g.p={straight,straight+.38*norm(D)*(4*g.t.*(1-g.t))*normal};
    end
    for j=1:2
        g.p{j}([1 end],:)=[A;B];
        g.z{j}=sampleDrawVC(r.phi,r.q,num2cell(g.p{j},1));
        if any(~isfinite(g.z{j})),return;end
    end
    P=vertcat(g.p{:});g.lo=min(P,[],1);g.hi=max(P,[],1);g.span=max(g.hi-g.lo);
    if ~isfinite(g.span)||g.span<=0,return;end
    if g.dim==2
        [g.X,g.Y]=meshgrid(linspace(g.lo(1)-.15*g.span,g.hi(1)+.15*g.span,101),...
            linspace(g.lo(2)-.15*g.span,g.hi(2)+.15*g.span,101));
        g.Z=sampleDrawVC(r.phi,r.q,{g.X,g.Y});
    end
    g.va=tx(r.values(1));g.vb=tx(r.values(2));g.work=tx(r.result);g.expr=tx(r.phi);
    r.graphs={'Two example paths','Potential along each path'};
    if g.dim==2 && all(isfinite(g.Z),'all')
        r.graphs{3}='3D potential and endpoint work';
        r.checks{end+1}='!Height is potential. The two paths can climb differently but their endpoint heights agree. The dotted vertical change at B gives the work.';
    end
    r.plot=@(ax,page,scale)drawEndpointsVC(ax,page,scale,g);
    r.checks{end+1}='!The two plotted routes are illustrations. Compare the changes in potential, not areas under these curves.';
catch
    r.checks{end+1}='!Numerical samples unavailable. The endpoint calculation is symbolic.';
end
end

function drawPotentialVC(ax,g,scale,ink,colors)
% The third coordinate is phi, never physical z. The dashed comparison
% runs horizontally at phi(A), then vertically at B by exactly W.
set(ax,'Box','off','Projection','orthographic','SortMethod','depth');
Z=g.Z;X=g.X;Y=g.Y;
lo=min([Z(:);g.z{1};g.z{2}]);hi=max([Z(:);g.z{1};g.z{2}]);
dz=hi-lo;if dz==0,dz=1;end
surf(ax,X,Y,Z,'FaceColor',[.49 .78 .75],'FaceAlpha',.36,'EdgeColor','none','Tag','potentialSheet');
j=1:10:size(X,1);
plot3(ax,X(:,j),Y(:,j),Z(:,j),'Color',[.67 .79 .79],'LineWidth',.55);
plot3(ax,X(j,:).',Y(j,:).',Z(j,:).','Color',[.67 .79 .79],'LineWidth',.55);
p=g.p{1};e=p([1 end],:);v=g.z{1}([1 end]);
if ~g.loop && v(1)~=v(2)
    plot3(ax,e(:,1),e(:,2),[v(1) v(1)],'--','Color',ink,'LineWidth',1.25);
    plot3(ax,e([2 2],1),e([2 2],2),v,':','LineWidth',3,'Color',ink,'Tag','potentialDifference');
end
for j=1:2
    p=g.p{j};
    handles(j)=plot3(ax,p(:,1),p(:,2),g.z{j},'Color',colors{j},'LineWidth',3.3,'Tag','liftedRoute'); %#ok<AGROW>
end
names={'Path 1','Path 2','Start A','End B'};
if g.loop,names={'Loop 1','Loop 2','A = B'};end
markers={'o','s'};fill={ink,[.02 .49 .39]};
for j=1:numel(names)-2
    handles(j+2)=plot3(ax,e(j,1),e(j,2),v(j),markers{j},'MarkerFaceColor',fill{j},...
        'MarkerEdgeColor','w','MarkerSize',10);
end
legend(ax,handles,names,'Location','southoutside','Orientation','horizontal','TextColor',ink,...
    'Color','white','Box','off','FontSize',round(10*scale));
xlim(ax,[min(X(:)) max(X(:))]);ylim(ax,[min(Y(:)) max(Y(:))]);zlim(ax,[lo-.08*dz hi+.08*dz]);
pbaspect(ax,[max(g.hi-g.lo+.3*g.span,.56*g.span) .77*g.span]);
% Prefer a camera looking across both paths, with A on the left.
delta=diff(e);az=-34;
if ~g.loop
    az=atan2d(delta(2),delta(1));az=az+22;
end
view(ax,az,31);
xlabel(ax,'x');ylabel(ax,'y');zlabel(ax,'Potential \phi(x,y)');
potentialTitleVC(ax,g,scale,ink,true);
end

function potentialTitleVC(ax,g,scale,ink,lift)
headline='\phi(\mathbf r(t))';
if lift,headline='\phi(x,y)';end
name=headline;
if lift && numel(g.expr)<65 && ~contains(g.expr,'\begin'),headline=[name '=' g.expr];end
relation='W=\phi(B)-\phi(A)';
values=['\phi(A)=' g.va '\qquad\phi(B)=' g.vb '\qquad W=' g.work];
if numel(values)>110 || contains(values,'\begin'),values=relation;end
make=@(a)['$' a '$'];
h=title(ax,{make(headline),make(values)},'Interpreter','latex','FontUnits','pixels',...
    'FontSize',round(16*scale),'FontWeight','normal','Color',ink);
h.Units='pixels';
if h.Extent(3)>max(235,ax.OuterPosition(3)-30)
    if numel(g.work)<22 && ~contains(g.work,'\begin'),relation=[relation '=' g.work];end
    h.String={make(name),make(relation)};
end
end

function drawEndpointsVC(ax,page,scale,g)
cla(ax,'reset');hold(ax,'on');grid(ax,'on');
ink=[.10 .18 .27];colors={[.04 .32 .68],[.83 .32 .05]};styles={'-','--'};
set(ax,'Color','white','XColor',ink,'YColor',ink,'ZColor',ink,'FontUnits','pixels',...
    'FontSize',round(13*scale),'GridAlpha',.15,'Box','on');
if page==3
    drawPotentialVC(ax,g,scale,ink,colors);hold(ax,'off');return
end
names={'Path 1','Path 2','Start A','End B'};
if g.loop,names={'Loop 1','Loop 2','A = B'};end
if page==1
    draw=@plot;msg='Same endpoints, different paths';
    if g.dim==3
        draw=@plot3;view(ax,34,22);zlabel(ax,'z');
    elseif min(g.Z,[],'all')<max(g.Z,[],'all')
        contour(ax,g.X,g.Y,g.Z,10,'LineColor',[.69 .78 .82],'HandleVisibility','off');
        msg='Grey lines show constant \phi(x,y)';
    end
    if g.loop && g.dim==3,msg='Both loops return to A';end
    for j=1:2
        p=num2cell(g.p{j},1);
        h(j)=draw(ax,p{:},styles{j},'Color',colors{j},'LineWidth',2.2); %#ok<AGROW>
    end
    points=g.p{1}([1 end],:);
    lo=g.lo-.15*g.span;hi=g.hi+.15*g.span;
    xlim(ax,[lo(1) hi(1)]);ylim(ax,[lo(2) hi(2)]);
    if g.dim==3,zlim(ax,[lo(3) hi(3)]);end
    daspect(ax,[1 1 1]);xlabel(ax,'x');ylabel(ax,'y');
    title(ax,{'Illustrative paths in the field',msg},'Color',ink);
else
    draw=@plot;
    for j=1:2
        h(j)=plot(ax,g.t,g.z{j},styles{j},'Color',colors{j},'LineWidth',2.2); %#ok<AGROW>
    end
    points=[0 g.z{1}(1);1 g.z{1}(end)];
    z=[g.z{1}(:);g.z{2}(:)];pad=.14*(max(z)-min(z));if pad==0,pad=1;end
    xlim(ax,[-.04 1.04]);ylim(ax,[min(z)-pad max(z)+pad]);
    xlabel(ax,'Path parameter t');ylabel(ax,'Potential \phi(r(t))');
    if g.loop,names={'Loop 1','Loop 2','Start A','End A'};end
    potentialTitleVC(ax,g,scale,ink,false);
end
markers={'o','s'};fill={ink,[.02 .49 .39]};
for j=1:numel(names)-2
    xp=num2cell(points(j,:));
    h(j+2)=draw(ax,xp{:},markers{j},'MarkerFaceColor',fill{j},...
        'MarkerEdgeColor','w','MarkerSize',9);
end
legend(ax,h,names,'Location','southoutside','Orientation','horizontal','TextColor',ink,'Box','off');
hold(ax,'off');
end

function s=regionFormVC6(s,id)
s.lecture='VC6';s.pairs=3;
s.labels={'Integrand f(x,y)','Region or polygon vertices','Order (inner first)','Your result (opt.)','Calculate'};
s.heights=[52 82 35 35 32];
s.choices={[],[],{'dy dx','dx dy'},[],{'Integral','Mass and centre'}};
s.hint='Use 1 for area, height for signed volume or density for mass. Enter bounds or polygon vertices. Presets replace all inputs.';
s.note=['Bounds e.g. 0 <= x <= 2, x <= y <= 3. Give each new region on a new line. ' ...
    'Or [0,0] -> [2,0] -> [1,2]. Change order to re-slice vertices.'];
pieces=' Field pieces, one per line e.g. x+y, -1 <= x < 2 or x+y | -1 | 2 (x). Also abs(x) <= 1.';
switch id
    case 11
        s.operatorTex='\int\!\!\int_D f(x,y)\,dA';
        s.note=[s.note pieces];
        s.presets={'Slice a polygon','Area between curves','Split the region','Mass and centre - plate'};
        s.examples={{'x+2*y','[0,0] -> [3,0] -> [1,2]','dy dx','','Integral'},...
            {'1','0 <= x <= 2, x^2 <= y <= 2*x','dy dx','','Integral'},...
            {'x+y',sprintf('0 <= x <= 1, 0 <= y <= 2*x\n1 <= x <= 3, 0 <= y <= 3-x'),'dy dx','','Integral'},...
            {'1+x','0 <= y <= 1, 0 <= x <= 2-y','dx dy','','Mass and centre'}};
    case 12
        s.labels{1}='Integrand f(x,y,z)';s.labels{2}='Solid bounds';
        s.choices{3}={'dz dy dx','dz dx dy','dy dz dx','dy dx dz','dx dz dy','dx dy dz'};
        s.operatorTex='\int\!\!\int\!\!\int_V f(x,y,z)\,dV';
        s.hint='Volume integral. Use 1 for volume or density for mass. Inner limits may depend on outer variables. Presets replace all inputs.';
        s.note=['Example 0 <= x <= 1, 0 <= y <= x, 0 <= z <= x+y. One solid per line. ' ...
            'For Mass and centre, check the mass in Your result.' pieces];
        s.presets={'Volume below a plane','Integrate a box','Mass and centre - solid'};
        s.examples={{'1','0 <= x <= 2, 0 <= y <= 2-x, 0 <= z <= 2-x-y','dz dy dx','','Integral'},...
            {'x*y+z^2','0 <= x <= 1, 1 <= y <= 3, -1 <= z <= 1','dx dz dy','','Integral'},...
            {'k*(1+x)','0 <= x <= 2, 0 <= y <= 1, 0 <= z <= 3','dz dy dx','','Mass and centre'}};
    case 13
        s.labels{1}='Field [P,Q] or P*dx + Q*dy';
        s.labels{5}='Direction and method';
        s.choices{5}={'Counterclockwise','Clockwise','Verify - counterclockwise','Verify - clockwise'};
        s.operatorTex='\oint_{C^+} P\,dx+Q\,dy=\int\!\!\int_D(Q_x-P_y)\,dA';
        s.hint='Green (2D Stokes) computes circulation here, along the loop. Flux measures flow across it. Presets replace all inputs.';
        s.note=['Use a smooth field. Choose direction even for vertices. Verify checks the boundary directly. ' s.note ' Use Line integrals for a given path.'];
        s.presets={'Green and direct check','Green - clockwise','Green - curved edges',...
            'Unit circle - flow along the rim','Unit circle - flow across the rim'};
        disk='-1 <= x <= 1, -sqrt(1-x^2) <= y <= sqrt(1-x^2)';
        s.examples={{'[y^2,3*x+y]','[0,0] -> [3,0] -> [2,1] -> [0,1]','dy dx','','Verify - counterclockwise'},...
            {'-2*y*dx+x*dy','-1 <= x <= 1, 0 <= y <= 2','dx dy','','Clockwise'},...
            {'[x-y,x*y]','0 <= x <= 1, x^2 <= y <= x','dy dx','','Counterclockwise'},...
            {'[-y,x]',disk,'dy dx','','Counterclockwise'},...
            {'[x,y]',disk,'dy dx','','Counterclockwise'}};
end
s.demo=s.examples{1};
end

function [parts,V,L]=regionsVC6(raw,vars)
% Each complete set of inequalities is one Cartesian subregion. The box
% for order determines nesting, independent of the order of the rows.
if isempty(raw),error('VC:Bounds','Enter the bounds of the region.');end
n=numel(vars);V=[];parts={};L={};names=arrayfun(@(i)char(vars(i)),1:n);
if n==2 && (startsWith(raw,'[')||contains(raw,{'->',char(8594)}))
    [parts,V,L]=polygonVC6(raw,vars);return
end
raw=replace(raw,{'≤','≥'},{'<=','>='});
% Protect commas inside a bracket or function from the row splitter.
level=cumsum(ismember(raw,'([')-ismember(raw,')]'));
raw(raw==',' & level==0)=newline;
items=regexp(raw,'[;\r\n]+','split');
if mod(numel(items),n)~=0 || numel(items)>16*n
    error('VC:Bounds','Enter a lower and upper limit for each coordinate, e.g. 0 <= x <= 2, x <= y <= 3. Use up to 16 complete sets.');
end
for j=1:n:numel(items)
    B=sym(zeros(n,2));seen=false(1,n);labels=cell(1,n);
    for k=j:j+n-1
        [letter,b,str]=boundVC6(strtrim(items{k}));
        i=find(names==letter,1);
        if isempty(i)||seen(i)
            error('VC:Bounds','Use each coordinate once in every region. Check the row for %s.',letter);
        end
        unbound=intersect(symvar(b),[sym('x') sym('y') sym('z') vars]);
        if ~all(ismember(unbound,vars(1:i-1)))
            error('VC:Order','The %s limits can depend only on coordinates integrated later. Change the order or rewrite the limits for the new slice.',letter)
        end
        B(i,:)=b;labels{i}=str;seen(i)=true;
    end
    for i=1:numel(parts)
        if isequal(parts{i},B),error('VC:Bounds','This region is repeated. Include it once.');end
    end
    parts{end+1}=B; %#ok<AGROW>
    if numel(items)>n,L{end+1}=['#Region ' num2str(numel(parts))];end %#ok<AGROW>
    L=[L labels]; %#ok<AGROW>
end
end

function [letter,b,str]=boundVC6(item)
% Preserve strict and inclusive endpoints in the readback. They have
% identical integrals for regular densities. Green uses the closure.
plain=regexp(item,'^([^<>=]+?)\s*(<=|<|>=|>)\s*([xyzuv])\s*(<=|<|>=|>)\s*([^<>=]+)$','tokens','once');
op={'<=','<='};
if ~isempty(plain)
    letter=plain{3};op=plain([2 4]);lim=plain([1 5]);
    if startsWith(op{1},'>') && startsWith(op{2},'>')
        op=strrep(fliplr(op),'>','<');lim=fliplr(lim);
    end
    if ~all(startsWith(op,'<')),error('VC:Bounds','Use two inequalities pointing the same way.');end
else
    ab=regexp(item,'^abs\s*\(\s*([xyzuv])\s*\)\s*(<=|<)\s*([^<>=]+)$','tokens','once');
    pair=regexp(item,'^([xyzuv])\s*\|\s*([^|]+)\|\s*([^|]+)$','tokens','once');
    if isempty(pair),pair=regexp(item,'^([xyzuv])\s*=\s*\[\s*([^,]+),\s*([^,]+)\]$','tokens','once');end
    if ~isempty(ab)
        letter=ab{1};op=ab([2 2]);lim={['-(' ab{3} ')'],ab{3}};
    elseif ~isempty(pair)
        letter=pair{1};lim=pair(2:3);
    else
        error('VC:Bounds','Use 0 <= x <= 1, abs(x) <= 1 or x | 0 | 1. Include bounds for every coordinate.');
    end
end
b=sym([0 0]);shown=cell(1,2);
for i=1:2
    [p,src]=entryVC(lim{i},'Bound');
    if ~isscalar(p),error('VC:Bounds','Each bound must be a scalar.');end
    b(i)=p;form=Math3InputTex(src,p);
    if isempty(form),shown{i}=tx(p);else,shown{i}=form{1};end
end
if isAlways(b(1)>b(2),'Unknown','false')
    error('VC:Bounds','The lower %s bound exceeds the upper bound. Recheck the slice.',letter);
end
op=strrep(op,'<=','\leq ');
str=[shown{1} ' ' op{1} letter ' ' op{2} shown{2}];
end

function checkSlicesVC6(vars,parts)
% Numerical probes detect errors, never establish a global inequality.
for j=1:numel(parts)
    B=parts{j};pts={};
    for k=1:numel(vars)
        if ~all(ismember(symvar(B(k,:)),vars(1:k-1))),break;end
        if k==1
            lo=double(B(k,1));hi=double(B(k,2));
        else
            lo=sampleDrawVC(B(k,1),vars(1:k-1),pts);
            hi=sampleDrawVC(B(k,2),vars(1:k-1),pts);
        end
        if any(~isfinite([lo(:);hi(:)])) || ~isreal([lo hi])
            error('VC:Domain','Region %d has a nonreal or undefined %s limit. Check its domain.',j,char(vars(k)))
        end
        if any(hi<lo-64*eps(max(1,max(abs([lo(:);hi(:)])))),'all')
            error('VC:Bounds','Region %d has crossed %s limits. Split at the crossing or correct the bounds.',j,char(vars(k)))
        end
        if k==numel(vars),continue;end
        f=linspace(0,1,65);
        % Stay just inside curved outer edges when testing an inner root.
        if k==2,f([1 end])=[1e-10 1-1e-10];end
        grid=lo(:)+(hi(:)-lo(:))*f;
        grid(:,1)=lo(:)+(hi(:)-lo(:))*f(1);grid(:,end)=hi(:)-(hi(:)-lo(:))*(1-f(end));
        if k==2,pts{1}=repmat(pts{1}(:),1,numel(f));end
        pts{k}=grid; %#ok<AGROW>
    end
end
end

function [parts,fields]=splitFieldVC6(vars,parts,f,data)
% Split at actual changes of formula before integrating. The value on a
% single interface is retained in the preview and has zero volume.
if isempty(data),fields=repmat({f},size(parts));return;end
j=find(ismember(vars,sym(data.axis)),1);
if isempty(j),error('VC:Pieces','Use a coordinate from this region for the pieces.');end
out={};fields={};defs=data.bounds;
for k=1:numel(parts)
    B=parts{k};limits=B(j,:);
    if ~isempty(symvar(limits))
        error('VC:Pieces','For pieces in %s, use numerical limits on %s. Split the region first or make %s the outer coordinate.',data.axis,data.axis,data.axis);
    end
    cuts=limits;
    for i=1:numel(defs)
        if defs(i).other,continue;end
        for edge=[defs(i).lo defs(i).hi]
            if ~isempty(symvar(edge)),error('VC:Pieces','Use numerical breakpoints for a piecewise density.');end
            if isAlways(edge>limits(1) & edge<limits(2)),cuts(end+1)=edge;end %#ok<AGROW>
        end
    end
    [~,ix]=sort(double(cuts));cuts=cuts(ix);
    for h=1:numel(cuts)-1
        if isequal(cuts(h),cuts(h+1)) && numel(cuts)>2,continue;end
        B(j,:)=cuts(h:h+1);mid=sum(B(j,:))/2;g=sym(0);
        for i=1:numel(defs)
            if defs(i).other,g=data.values{i};
            elseif isAlways(mid>defs(i).lo & mid<defs(i).hi)
                g=data.values{i};break
            end
        end
        out{end+1}=B;fields{end+1}=g; %#ok<AGROW>
    end
end
parts=out;
end

function [regions,vertices,rows]=polygonVC6(raw,vars)
% An ordered outline defines a region. The Green direction is independent.
[legs,t,rows,kind]=linePathVC(strtrim(raw),'','');
if ~strcmp(kind,'vertices') || numel(legs)<2 || numel(legs(1).path)~=2
    error('VC:Polygon','Enter at least three planar vertices in order, e.g. [0,0] -> [4,0] -> [1,2].')
end
paths=vertcat(legs.path);
vertices=[subs(paths,t,0);subs(paths(end,:),t,1)];
if ~isempty(symvar(vertices)) || ~realFiniteVC(vertices)
    error('VC:Polygon','Use finite numerical (x,y) vertices. For parameters, enter bounds instead.')
end
if zeroVC(vertices(1,:)-vertices(end,:))
    vertices=vertices(1:end-1,:);rows(end)=[];
end
n=size(vertices,1);
if n<3 || n>16
    error('VC:Polygon','Use 3 to 16 different vertices. Closing the outline is automatic.')
end
next=[2:n 1];
% For each directed edge, test all vertices for contact and side changes.
% Non-adjacent touches and backtracking along an edge are invalid too.
D=vertices(next,:)-vertices;
X=repmat(vertices(:,1).',n,1);X=X-X.';
Y=repmat(vertices(:,2).',n,1);Y=Y-Y.';
side=double(sign(simplify(repmat(D(:,1),1,n).*Y-repmat(D(:,2),1,n).*X)));
between=double(sign(simplify(X.*X(next,:)+Y.*Y(next,:))))<=0;
touch=side==0 & between;
touch(sub2ind([n n],1:n,1:n))=false;
touch(sub2ind([n n],1:n,next))=false;
straddle=side.*side(:,next)<0;
if any(touch | (straddle & straddle.'),'all')
    error('VC:Polygon','Use a simple polygon. Check the vertex order for crossings, repeated points or overlapping edges.')
end
rows{1}='!Polygon vertices in (x,y) order. Join the last vertex to the first to enclose the region.';
% Sort by the outer coordinate. Within each open strip the set and
% order of intersected edges are fixed. Pair them to cover concavities.
V=vertices;
if strcmp(char(vars(1)),'y'),V=V(:,[2 1]);end
u=V(:,1);v=V(:,2);
[idx,change]=polygonSortVC6(u);
cuts=u(idx(change));rankU=zeros(n,1);rankU(idx)=cumsum(change);
regions={};
for k=1:numel(cuts)-1
    a=cuts(k);b=cuts(k+1);
    left=rankU<=k;
    i=find(xor(left,left(next)));j=reshape(next(i),[],1);
    m=(v(j)-v(i))./(u(j)-u(i));
    lines=simplify(v(i)+m.*(vars(1)-u(i)));
    [order,uniqueLine]=polygonSortVC6(subs(lines,vars(1),(a+b)/2));
    if isempty(i) || mod(numel(i),2) || ~all(uniqueLine)
        error('VC:Polygon','Could not pair edges. Check the outline or give explicit bounds.')
    end
    for p=1:2:numel(i)
        regions{end+1}=[a b;lines(order(p)) lines(order(p+1))]; %#ok<AGROW>
    end
end
rows{end+1}=['!Split at vertex ' char(vars(1)) ' values. Between cuts, pair the crossed edges in increasing ' char(vars(2)) ' order.'];
end

function [idx,change]=polygonSortVC6(values)
% Order numerically but retain the original symbolic bounds.
[~,idx]=sort(double(values));
steps=double(sign(simplify(values(idx(2:end))-values(idx(1:end-1)))));
if any(steps<0) || any(~isfinite(steps))
    error('VC:Polygon','The edge positions are too close to order reliably. Enter explicit bounds.')
end
change=[true;steps(:)>0];
end

function r=regionSolveVC6(id,mode,v,preview,s)
r.mode=mode;r.status='Preview';r.result=[];r.target=[];r.direct=[];r.centre=[];
r.answer={};r.working={};r.checks={};r.plot=[];r.graphs={};r.reuse=cell(0,2);
r.inputWarning=s.inputWarning(v);isGreen=id==13;n=2+(id==12);
q=[sym('x') sym('y') sym('z')];xyz=q;q=q(1:n);
for j=[3 5]
    if isempty(v{j}),v{j}=s.choices{j}{1};end
    k=find(strcmpi(v{j},s.choices{j}),1);
    if isempty(k),error('VC:Option','Check the integration order and calculation method.');end
    v{j}=s.choices{j}{k};
end
r.order=v{3};r.operation=v{5};density=strcmp(v{5},'Mass and centre');
letters=fliplr(regexp(v{3},'[xyz]','match'));
vars=sym(zeros(1,n));
for j=1:n,vars(j)=sym(letters{j});end
[parts,V,bounds]=regionsVC6(v{2},vars);
if isGreen && contains(v{1},{'<','>','|','≤','≥'})
    error('VC:Green','Green requires continuous first partials. Check pieces and interfaces separately, or use Line integrals.');
end
data=[];
if ~isGreen && contains(v{1},{'<','>','|','≤','≥'})
    [f,source,~,data]=fieldVC(v{1},id);rows={};
    for j=1:numel(source)
        rows=[rows echoVC('f',source{j},data.values{j}) data.regions(j)]; %#ok<AGROW>
    end
    rows{end+1}='!Gaps are zero unless an otherwise row is given.';
else
    [f,rows]=lineFieldVC(v{1},1+4*isGreen,q);
end
if numel(f)~=1+isGreen || (n==2 && ~isempty(regexp(v{1},'\<z\>','once')))
    if isGreen,error('VC:Field','Give a planar field [P,Q] or P*dx+Q*dy.');end
    error('VC:Field','Use a scalar integrand in the coordinates of the region.');
end
[mine,guess]=optionalVC(v{4},'Your answer');
if ~isempty(mine) && (~isscalar(mine)||~isempty(intersect(xyz,symvar(mine))))
    error('VC:Answer','Enter the final scalar value with all coordinates integrated out.');
end
r.q=q;r.field=f;r.regions=parts;r.variables=vars;r.vertices=V;
desc=['!Cartesian coordinates. Integrate ' strjoin(fliplr(letters),' then ') '. ' v{5} '.'];
r.preview=[{'#What MATLAB read'} rows {desc} bounds guess];
if ~isempty(V)
    if isGreen,r.preview{end+1}='!The vertices define the region. The direction menu sets the sign for Green.';end
    r.preview{end+1}='#Slice limits from the vertices';
    for j=1:numel(parts)
        B=parts{j};
        r.preview{end+1}=[sprintf('D_{%d}:\\quad ',j) tx(B(1,1)) '\leq ' letters{1} '\leq ' tx(B(1,2)) ...
            ',\quad ' tx(B(2,1)) '\leq ' letters{2} '\leq ' tx(B(2,2))];
    end
end
if numel(parts)>1 && isempty(V),r.preview{end+1}='!Each set of bounds is added once. Check that their interiors do not overlap.';end
if preview,return;end
ids=unique([xyz reshape(symvar([f mine]),1,[]) reshape(symvar(vertcat(parts{:})),1,[])],'stable');
old=assumptions(ids);restore=onCleanup(@()restoreVC(ids,old));
for j=1:numel(ids),assume(ids(j),'real');end
if isempty(V),checkSlicesVC6(vars,parts);end
r.status='Calculated';dir=0;verify=false;label='I';integrand=f;
r.checks={'#Region and limits','!Check that every slice runs from lower to upper across the entire region. Numerical samples can catch crossings but cannot prove the bounds.'};
if ~isempty(setdiff(symvar(vertcat(parts{:})),vars))
    r.checks{end+1}='!Assume parameters give real, finite, ordered limits. Check these restrictions before using the result.';
end
if isGreen
    dir=1;if ismember(k,[2 4]),dir=-1;end
    verify=k>=3;
    [r,integrand]=greenSetupVC6(r,f,q,dir);
    label='W';
else
    r.working={'#Set up the integral',...
        '!Use Cartesian slices. Hold all remaining coordinates fixed while integrating the innermost variable.'};
    if density
        label='m';
        if isempty(data) && isAlways(f<0,'Unknown','false'),error('VC:Density','Mass needs a nonnegative density. For signed quantities choose Integral.');end
        r.working=[r.working {'!Use the field as a nonnegative density. Divide each first moment by the total mass.'}];
    elseif isempty(data) && isequal(f,sym(1))
        if n==2,label='A';else,label='V';end
    end
    r.checks{end+1}='!Use finite integrable data. Keep original domain restrictions. Reversing the order on a nonrectangular region requires new bounds.';
end
r.working{end+1}=['!Order from the inside out. ' strjoin(fliplr(letters),' then ') '.'];
if ~isempty(V)
    r.working=[r.working {'!Draw the polygon. For each strip, intersect a slice with the edges. Use the line through each pair of edge vertices.',...
        'v=v_1+\frac{v_2-v_1}{u_2-u_1}(u-u_1)',...
        ['u=' letters{1} ',\quad v=' letters{2}]}];
end
r.working{end+1}=['!The outer coordinate is ' letters{1} '. Each inner bound may use only the coordinates further out.'];
if n==2 && strcmp(letters{1},'x'),r.working{end+1}='!Vertical slice. Read y from bottom to top.';
elseif n==2,r.working{end+1}='!Horizontal slice. Read x from left to right.';
else,r.working{end+1}=['!Project onto the ' letters{1} letters{2} ' plane. The innermost limits run between the two surfaces.'];
end
[parts,fields]=splitFieldVC6(vars,parts,integrand,data);
if ~isempty(data),r.working{end+1}='!Split at the changes of formula. An isolated endpoint has zero area or volume.';end
[val,L,partials,totals]=nestedVC6(fields,vars,parts);
r.working=[r.working L];r.integrand=integrand;
if isGreen
    val=dir*val;
    if dir<0,r.working{end+1}=['W=-\left(' tx(-val) '\right)=' tx(val)];end
    if ~wholeSpaceVC6(v{1})
        r.status='Check domain';
        r.answer=[{'!Area side only. Check continuous first partials throughout the region and its boundary before identifying this with circulation.'} ...
            resultVC('I_{\rm area,signed}',val) {'!A singularity can invalidate Green even when the curl simplifies to zero. Use Line integrals for the actual boundary.'}];
        r.working{end+1}='!The theorem is conditional. The original domain still needs checking.';
        r.graphs={};r=regionGraphsVC6(r,vars,parts,dir);return
    end
end
r.result=val;r.target=val;
r.answer=resultVC(label,val);
r.reuse=[{'Result',val};r.reuse];
if isGreen
    r.answer=[r.answer resultVC('Q_x-P_y',integrand)];
    if dir<0,reason='!Clockwise circulation is the negative of the positive area integral.';
    else,reason='!Positive direction. Counterclockwise travel keeps the region on the left.';end
    r.answer{end+1}=reason;
    if verify,r=verifyGreenVC6(r,vars,parts,V,dir);end
elseif density
    r=centreVC6(r,q,vars,parts,fields,val);
elseif strcmp(label,'A')||strcmp(label,'V')
    r.answer{end+1}='!Integrating 1 gives the geometric measure of the region. A negative result signals reversed limits.';
else
    r.answer{end+1}='!A signed total. Positive and negative contributions can cancel.';
end
if ~isempty(partials) && ~contains(char(partials(1)),'piecewise(')
    r.reuse(end+1,:)={'After first integral (region 1)',partials(1)};
end
if ~isempty(mine),r=checkVC(mine,r);end
r=regionGraphsVC6(r,vars,parts,dir,fields,partials,totals);
end

function ok=wholeSpaceVC6(raw)
% Reuse the conservative smoothness check. Ignore only the field label.
raw=regexprep(raw,'^[A-Za-z]\w*(?:\([xyz](?:,\s*[xyz])*\))?\s*=(?!=)','');
ok=wholeSpaceVC(raw);
end

function [total,L,first,sumParts]=nestedVC6(f,vars,parts,singleLabel)
% Bounds are outside in. Keep each definite result so the remaining
% integrals can be displayed without integrating the expression again.
if nargin<4,singleLabel='';end
n=numel(vars);sumParts=sym(zeros(1,numel(parts)));L={};first=sumParts;
for k=1:numel(parts)
    B=parts{k};chain=sym(zeros(1,n+1));chain(end)=f{k};
    for j=n:-1:1
        g=pathValueVC(chain(j+1),vars(j),B(j,1),B(j,2),k);
        if hasUnresolvedVC6(g,vars(j))
            error('VC:Unresolved','No closed form at the %s step in region %d. Try another order or split the bounds.',char(vars(j)),k);
        end
        chain(j)=g;
    end
    first(k)=chain(n);sumParts(k)=chain(1);
    name=sprintf('I_{%d}',k);
    if isscalar(parts) && ~isempty(singleLabel),name=singleLabel;end
    order=arrayfun(@(i)char(vars(i)),n:-1:1,'UniformOutput',false);
    heading=sprintf('#Region %d - integrate %s',k,strjoin(order,', '));
    L=[L {heading} iteratedWorkVC(name,vars,B,chain)]; %#ok<AGROW>
end
total=simplify(sum(sumParts));
if numel(parts)>1
    L{end+1}='#Combine the regions';
    for k=1:numel(parts),L{end+1}=[sprintf('I_{%d}=',k) tx(sumParts(k))];end %#ok<AGROW>
    L{end+1}=['I=\sum_{j=1}^{' num2str(numel(parts)) '}I_j=' tx(total)];
end
end

function L=iteratedWorkVC(name,vars,B,chain)
% chain(j) is what remains after integrating variables end down to j.
% Retain every outer bound and differential during endpoint evaluation.
n=numel(vars);L={};left='';right='';
bounds=cell(1,n);differentials=cell(1,n);
for j=1:n
    bounds{j}=left;differentials{j}=right;
    left=[left '\int_{' tx(B(j,1)) '}^{' tx(B(j,2)) '}']; %#ok<AGROW>
    right=['\,d' tx(vars(j)) right]; %#ok<AGROW>
end
L{1}=[name '=' left '\left(' tx(chain(end)) '\right)' right];
for j=n:-1:1
    a=B(j,1);b=B(j,2);value=chain(j);
    [matched,H,hi,lo]=primitiveVC(chain(j+1),vars(j),a,b,value);
    outer=bounds{j};d=differentials{j};
    if matched
        L{end+1}=['=' outer '\left[' tx(H) '\right]_{' tx(a) '}^{' tx(b) '}' d]; %#ok<AGROW>
        if ~isequal(lo,sym(0))
            diffText=['\left(' tx(hi) '\right)-\left(' tx(lo) '\right)'];
            if j>1
                L{end+1}=['=' outer '\left(' diffText '\right)' d]; %#ok<AGROW>
            else
                L{end+1}=['=' diffText]; %#ok<AGROW>
            end
        end
    else
        L{end+1}=['!Evaluate the definite integral in ' char(vars(j)) ' directly. Check any changes of formula.']; %#ok<AGROW>
    end
    if j>1
        L{end+1}=['=' outer '\left(' tx(value) '\right)' d]; %#ok<AGROW>
    else
        L{end+1}=['=' tx(value)]; %#ok<AGROW>
    end
end
end

function bad=hasUnresolvedVC6(g,v)
% has can fail on piecewise conditions even for an unrelated symbol.
bad=ismember(v,symvar(g)) || contains(char(g),'int(');
end

function r=centreVC6(r,q,vars,parts,f,m)
r.answer{end+1}='!Mass assumes a nonnegative density. A centre of mass requires positive total mass.';
if isAlways(m<=0,'Unknown','false')
    r.checks{end+1}='!Check the density. A nonpositive mass gives no physical centre of mass.';return
end
r.working{end+1}='#First moments and centre of mass';
symbol='\int\!\!\int_D';dv='\,dA';
if numel(q)==3,symbol='\int\!\!\int\!\!\int_V';dv='\,dV';end
centre=sym(zeros(size(q)));
for j=1:numel(q)
    product=cellfun(@(a)simplify(q(j)*a),f,'UniformOutput',false);t=tx(q(j));
    [moment,L]=nestedVC6(product,vars,parts);
    r.working=[r.working {['#Moment for ' t],...
        ['M_{' t '}=' symbol t '\rho' dv]} L ...
        {['\bar{' t '}=\frac{M_{' t '}}{m}=\frac{' tx(moment) '}{' tx(m) '}=' tx(simplify(moment/m))]}];
    centre(j)=simplify(moment/m);
end
r.centre=centre;label='(\bar{x},\bar{y})';
if numel(q)==3,label='(\bar{x},\bar{y},\bar{z})';end
r.answer=[r.answer resultVC(label,centre)];
r.reuse(end+1,:)={'Centre of mass',centre};
r.checks{end+1}='!Each coordinate of the centre must lie between the corresponding extreme coordinates of the region.';
end

function [r,curl]=greenSetupVC6(r,F,q,dir)
qx=diff(F(2),q(1));py=diff(F(1),q(2));curl=simplify(qx-py);
r.reuse={'Curl integrand',curl;'Vector field',F};
r.working={'#Green''s theorem - circulation',...
    '!Use continuous first partials on an open set covering the region and its boundary. Orient each simple piecewise smooth boundary with the interior on the left.',...
    '\oint_{\partial D}P\,dx+Q\,dy=\int\!\!\int_D(Q_x-P_y)\,dA',...
    ['P=' tx(F(1)) ',\quad Q=' tx(F(2))],...
    ['Q_x=' tx(qx) ',\quad P_y=' tx(py)],...
    ['Q_x-P_y=\left(' tx(qx) '\right)-\left(' tx(py) '\right)=' tx(curl)]};
if dir<0,r.working{end+1}='!Clockwise requested. Compute the positive area side, then negate once.';end
r.checks={'#Circulation and curl',...
    '!Use Q differentiated in x minus P differentiated in y. Reversing the direction reverses the sign. Internal edges of adjacent pieces cancel.'};
if ~any(ismember(symvar(curl),q))
    r.checks{end+1}='!Constant curl. Multiply it by area for a positive boundary, then apply the direction sign.';
end
end

function legs=greenEdgesVC6(p,vars,parts,V,dir)
legs={};
if ~isempty(V)
    next=[2:size(V,1) 1];
    crossSum=sum(V(:,1).*V(next,2)-V(next,1).*V(:,2));
    if sign(double(crossSum))~=dir,V=V([1 end:-1:2],:);end
    for j=1:size(V,1)
        legs{end+1}=V(j,:)+p*(V(next(j),:)-V(j,:)); %#ok<AGROW>
    end
else
    swap=strcmp(char(vars(1)),'y');
    for j=1:numel(parts)
        B=parts{j};a=B(1,1);b=B(1,2);u=vars(1);
        low=B(2,1);high=B(2,2);
        left=subs([low high],u,a);right=subs([low high],u,b);
        fwd=a+p*(b-a);back=b+p*(a-b);
        paths={[fwd subs(low,u,fwd)],[b right(1)+p*(right(2)-right(1))],...
            [back subs(high,u,back)],[a left(2)+p*(left(1)-left(2))]};
        if swap,paths=cellfun(@fliplr,paths,'UniformOutput',false);end
        if dir*(1-2*swap)<0
            paths=cellfun(@(v)subs(v,p,1-p),fliplr(paths),'UniformOutput',false);
        end
        legs=[legs paths]; %#ok<AGROW>
    end
end
end

function r=verifyGreenVC6(r,vars,parts,V,dir)
% Compute the boundary separately, using the original P,Q. For a polygon
% keep its actual edges, not the artificial seams of the slice partition.
p=sym('t');index=0;
while ismember(p,symvar([r.field reshape(vertcat(parts{:}),1,[])]))
    index=index+1;p=sym(['t' num2str(index)]);
end
old=assumptions(p);restore=onCleanup(@()restoreVC(p,old));assume(p,'real');
legs=greenEdgesVC6(p,vars,parts,V,dir);
steps={'#Independent boundary integral',...
    '!Traverse each edge in the selected direction. Contributions on shared edges cancel.',...
    ['\int_C P\,dx+Q\,dy=\int_0^1\mathbf F(\mathbf r)\cdot\mathbf r^{\prime}\,d' tx(p)]};
total=sym(0);count=0;
for j=1:numel(legs)
    path=simplify(legs{j});der=simplify(diff(path,p));
    if zeroVC(der),continue;end
    count=count+1;F=simplify(subs(r.field,r.q,path));f=simplify(sum(der.*F));
    [val,lines]=lineIntegralVC(f,p,sym(0),sym(1),count);
    if hasUnresolvedVC6(val,p)
        r.checks{end+1}='!Boundary check inconclusive. Evaluate the individual curves with Line integrals.';
        r.answer{end+1}='!The area calculation is complete. An independent boundary integral remained unevaluated.';return
    end
    steps=[steps {['#Edge ' num2str(count)],...
        ['\mathbf r(' tx(p) ')=' vecVC(path)],...
        ['\mathbf r^{\prime}=' vecVC(der)]} fixedStepsVC(path,p) {...
        ['d\mathbf r=(dx,dy)=' vecVC(der) '\,d' tx(p)],...
        ['\mathbf F(\mathbf r)=' vecVC(F)],...
        ['\mathbf F\cdot d\mathbf r=\left[' workProductsVC(F,der) '\right]\,d' tx(p)],...
        ['=\left(' tx(f) '\right)\,d' tx(p)]} lines(2:end) ...
        {['W_{' num2str(count) '}=' tx(val)]}]; %#ok<AGROW>
    total=total+val;
end
r.direct=simplify(total);delta=simplify(r.direct-r.result);
r.working=[r.working steps {'#Compare both calculations',...
    ['W_{\rm boundary}=\sum_{j=1}^{' num2str(count) '}W_j=' tx(r.direct)],...
    ['W_{\rm boundary}-W_{\rm Green}=' tx(delta)]}];
r.answer=[r.answer resultVC('W_{\rm boundary}',r.direct)];
r.reuse(end+1,:)={'Boundary integral',r.direct};
if zeroVC(delta)
    r.answer{end+1}='!The direct boundary integral and signed area result agree exactly.';
else
    r.answer{end+1}='!Agreement was not established. Check the original field, domain and boundary direction.';
end
r.checks=[r.checks {'#Boundary check',['W_{\rm boundary}-W_{\rm Green}=' tx(delta)]}];
end

function r=regionGraphsVC6(r,vars,regions,orientation,fields,partials,totals)
% Geometry remains available even when the integrand cannot be sampled.
if ~all(ismember(symvar(vertcat(regions{:})),vars))
    r.checks{end+1}='!For a region graph give numerical values to parameters in the bounds.';
    return
end
try
    g.dir=orientation;g.names=arrayfun(@(i)char(vars(i)),1:numel(vars));g.solid=numel(vars)==3;
    g.parts=cell(size(regions));n=161;if g.solid,n=55;end
    t=(1-cos(linspace(0,pi,n)))/2; % Cluster samples near curved ends.
    for k=1:numel(regions)
        b=regions{k};u=double(b(1,1))+double(b(1,2)-b(1,1))*t;
        u([1 end])=double(b(1,:));
        lo=sampleDrawVC(b(2,1),vars(1),{u});hi=sampleDrawVC(b(2,2),vars(1),{u});
        if any(~isfinite([u lo hi])) || any(hi<lo-64*eps(max(abs([lo hi]))))
            error('VC:Graph','Invalid slice')
        end
        h.outline=[u fliplr(u) u(1);lo fliplr(hi) lo(1)].';
        j=(n+1)/2;if hi(j)<=lo(j),[~,j]=max(hi-lo);end
        h.slice=[u(j) lo(j);u(j) hi(j)];h.section=j;
        if g.solid
            U=repmat(u,n,1);V=lo+t.'*(hi-lo);V([1 end],:)=[lo;hi];
            Z=cell(1,2);
            for side=1:2
                Z{side}=sampleDrawVC(b(3,side),vars(1:2),{U,V});
            end
            % At curved edges a square root may be just outside its domain
            % in floating point. Resample those edge points just inside.
            bad=~isfinite(Z{1}+Z{2});
            if any(bad,'all') && ~any(bad(2:end-1,2:end-1),'all')
                w=1e-10+(1-2e-10)*t;
                a=double(b(1,1))+double(b(1,2)-b(1,1))*w;
                L=sampleDrawVC(b(2,1),vars(1),{a});H=sampleDrawVC(b(2,2),vars(1),{a});
                X=repmat(a,n,1);Y=L+w.'*(H-L);
                for side=1:2
                    Z{side}(bad)=sampleDrawVC(b(3,side),vars(1:2),{X(bad),Y(bad)});
                end
            end
            if any(~isfinite(Z{1}+Z{2}),'all') || ...
                    any(Z{2} < Z{1}-64*eps(max(abs([Z{1}(:);Z{2}(:)]))),'all')
                error('VC:Graph','Invalid surface')
            end
            id=reshape(1:n*n,n,n);
            ix=[id(1,:) id(2:end,end).' id(end,end-1:-1:1) id(end-1:-1:1,1).'];
            h.low={U,V,Z{1}};h.high={U,V,Z{2}};
            h.wall={[U(ix);U(ix)],[V(ix);V(ix)],[Z{1}(ix);Z{2}(ix)]};
            i=id((n+1)/2,j);
            if Z{2}(i)<=Z{1}(i),[~,i]=max(Z{2}(:)-Z{1}(:));end
            h.column=i;
            h.line={[U(i) U(i)],[V(i) V(i)],[Z{1}(i) Z{2}(i)]};
        end
        g.parts{k}=h;
    end
    g.centre=[];
    if ~isempty(r.centre) && realFiniteVC(r.centre),g.centre=double(r.centre);end
    if g.solid
        r.graphs={'Solid and inner bounds','Projected region'};
        r.checks{end+1}='!The orange segment runs between the inner limits. Project onto the other two axes to check the remaining bounds.';
    elseif orientation~=0
        r.graphs={'Region and boundary direction'};
        r.checks{end+1}='!Arrows follow the chosen boundary direction around each piece. Opposite traversals of a shared edge cancel.';
    else
        r.graphs={'Region and inner bounds'};
        r.checks{end+1}='!Each orange slice runs from the lower to the upper inner bound at one fixed outer coordinate.';
    end
    % The geometry-only domain check supplies no fields or valid circulation.
    if nargin==7 && ~isempty(r.result)
        try
            [r,g]=heightPagesVC6(r,g,regions,vars,fields,partials,totals);
        catch
            r.checks{end+1}='!Height plot unavailable for this expression. The integral is computed symbolically, independently of the graph.';
        end
    end
    if orientation~=0 && ~isempty(r.result) && (~isempty(r.vertices)||isscalar(regions)) ...
            && all(ismember(symvar(r.field),r.q))
        % Only compare across one real rim, never across internal split lines.
        try
            trace=greenTraceVC6(r,vars,regions,orientation);
            if ~isempty(trace)
                g.trace=trace;
                r.graphs{end+1}='Along vs across the boundary';
                g.tracePage=numel(r.graphs);
                r.checks{end+1}='!The dot marks the start. Only the along component contributes to circulation. Reversing travel flips it but leaves the outward component unchanged.';
            end
        catch
            r.checks{end+1}='!Boundary components could not be sampled. Use the region and curl plots to check orientation.';
        end
    end
    r.plot=@(ax,page,scale)drawRegionVC6(ax,page,scale,g);
catch
    r.graphs={};r.plot=[];
    r.checks{end+1}='!Region sampling unavailable. Check the real domain and the order of your limits.';
end
end

function trace=greenTraceVC6(r,vars,regions,orientation)
% Use the exact same paths as the independent boundary check. Only the
% distance axis is approximated with chords. Tangents use the derivative.
trace=[];p=sym('t');
old=assumptions(p);restore=onCleanup(@()restoreVC(p,old));assume(p,'real');
legs=greenEdgesVC6(p,vars,regions,r.vertices,orientation);
t=(1-cos(linspace(0,pi,161)'))/2;m=(t(1:end-1)+t(2:end))/2;
d=0;path=[];arrows=[];values=[];
for j=1:numel(legs)
    a=legs{j};v=diff(a,p);if zeroVC(v),continue;end
    P=[sampleDrawVC(a(1),p,{t}),sampleDrawVC(a(2),p,{t})];
    X=sampleDrawVC(a(1),p,{m});Y=sampleDrawVC(a(2),p,{m});
    U=sampleDrawVC(v(1),p,{m});V=sampleDrawVC(v(2),p,{m});
    A=sampleDrawVC(r.field(1),r.q,{X,Y});B=sampleDrawVC(r.field(2),r.q,{X,Y});
    speed=hypot(U,V);
    if ~realFiniteVC([P(:);X;Y;A;B;speed]) || any(speed==0),return;end
    along=(A.*U+B.*V)./speed;
    across=orientation*(A.*V-B.*U)./speed;
    % Round away projection noise for tangential or purely normal fields.
    tol=64*eps(hypot(A,B));
    along(abs(along)<tol)=0;across(abs(across)<tol)=0;
    dist=[0;cumsum(hypot(diff(P(:,1)),diff(P(:,2))))];
    if dist(end)==0,continue;end
    s=(dist(1:end-1)+dist(2:end))/2;
    [~,k]=min(abs(s-dist(end)*[.18 .55 .84]),[],1);
    arrows=[arrows;X(k) Y(k) A(k) B(k)]; %#ok<AGROW>
    path=[path;P]; %#ok<AGROW>
    values=[values;d+s along across;NaN NaN NaN]; %#ok<AGROW>
    d=d+dist(end);
end
if d==0 || ~realFiniteVC(d),return;end
trace=struct('arrows',arrows,'path',path,'values',values,'length',d);
end

function drawTraceVC6(ax,g,ink,blue,orange,scale)
v=g.values;
a=plot(ax,v(:,1),v(:,2),'Color',orange,'LineWidth',2.6,'Tag','greenAlong');
b=plot(ax,v(:,1),v(:,3),'--','Color',blue,'LineWidth',1.8,'Tag','greenAcross');
xlim(ax,[0 g.length]);y=v(:,2:3);lo=min([0;y(:)]);hi=max([0;y(:)]);
pad=.12*(hi-lo);if pad==0,pad=1;end
ylim(ax,[lo-pad hi+pad]);grid(ax,'on')
xlabel(ax,'Distance s from the start dot');ylabel(ax,'Field component');
title(ax,{'Circulation uses the along component','Outward flux uses the across component'},'Color',ink);
legend(ax,[a b],{'Along  F \cdot T','Across  F \cdot n_{out}'},'Orientation','horizontal',...
    'Location','southoutside','TextColor',ink,'Color','white','FontSize',round(10*scale),'Box','off');
end


function drawRegionVC6(ax,page,scale,g)
cla(ax,'reset');hold(ax,'on');grid(ax,'on')
ink=[.10 .18 .27];teal=[0 .39 .38];orange=[.87 .30 .04];blue=[.09 .33 .72];
set(ax,'Color','white','XColor',ink,'YColor',ink,'ZColor',ink,'FontUnits','pixels',...
    'FontSize',round(13*scale),'GridAlpha',.15,'Box','on');
v=g.names;
if isfield(g,'tracePage') && page==g.tracePage
    drawTraceVC6(ax,g.trace,ink,blue,orange,scale);hold(ax,'off');return
end
if page>1+g.solid
    drawHeightVC6(ax,scale,g.sheets{page-1-g.solid},ink,blue,orange);
    hold(ax,'off');return
end
if g.solid && page==1
    [names,order]=sort(v);
    for k=1:numel(g.parts)
        h=g.parts{k};
        surf(ax,h.low{order},'FaceColor',blue,'FaceAlpha',.30,'EdgeColor','none');
        surf(ax,h.high{order},'FaceColor',teal,'FaceAlpha',.34,'EdgeColor','none');
        surf(ax,h.wall{order},'FaceColor',teal,'FaceAlpha',.12,'EdgeColor','none');
        edge=cellfun(@transpose,h.wall,'UniformOutput',false);
        plot3(ax,edge{order},'Color',teal,'LineWidth',.95)
        plot3(ax,h.line{order},'-o','Color',orange,'LineWidth',3,'MarkerFaceColor',orange);
    end
    view(ax,34,25);axis(ax,'padded');xlabel(ax,names(1));ylabel(ax,names(2));zlabel(ax,names(3));
    heading={'Solid and inner limits',sprintf('Orange segment along %c at fixed %c and %c',v(3),v(1),v(2))};
else
    [names,order]=sort(v(1:2));xlabel(ax,names(1));ylabel(ax,names(2));
    points=cellfun(@(h)h.outline(:,order),g.parts,'UniformOutput',false);
    if isfield(g,'trace'),points={g.trace.path};end
    allP=vertcat(points{:});lo=min(allP,[],1);hi=max(allP,[],1);
    span=hi-lo;span(span==0)=1;pad=.10*span;
    xlim(ax,[lo(1)-pad(1),hi(1)+pad(1)]);ylim(ax,[lo(2)-pad(2),hi(2)+pad(2)]);
    aspect=max(span,.35*max(span));pbaspect(ax,[aspect max(aspect)]);
    if isfield(g,'trace')
        % Keep field arrows and tangents in the same physical scale.
        daspect(ax,[1 1 1]);pbaspect(ax,'auto');
        pad=.15*max(span);
        xlim(ax,[lo(1)-pad,hi(1)+pad]);ylim(ax,[lo(2)-pad,hi(2)+pad]);
    end
    for k=1:numel(points)
        p=points{k};
        patch(ax,p(:,1),p(:,2),[.80 .93 .91],'EdgeColor',teal,'LineWidth',1.8);
    end
    for k=1:numel(points)
        if g.dir==0
            p=g.parts{k}.slice(:,order);
            plot(ax,p(:,1),p(:,2),'-o','Color',orange,'LineWidth',3,'MarkerFaceColor',orange,'MarkerEdgeColor','w');
        else
            p=points{k};
            units=span./aspect*max(aspect);
            if isfield(g,'trace')
                units=max(span)*[1 1];
                f=g.trace.arrows;len=max(hypot(f(:,3),f(:,4)));
                if len>0
                    a=.12*max(span)/len;
                    quiver(ax,f(:,1),f(:,2),a*f(:,3),a*f(:,4),0,'Color',ink,...
                        'MaxHeadSize',.8,'LineWidth',1.6,'Tag','greenField');
                end
                plot(ax,p(1,1),p(1,2),'o','MarkerSize',8,'MarkerFaceColor',ink,'MarkerEdgeColor','w');
            elseif g.dir*(order(2)-order(1))<0
                p=flipud(p);
            end
            boundaryArrowsVC6(ax,p,units,orange);
        end
    end
    label='Region D';if g.solid,label=['Projection onto the ' names '-plane'];end
    heading={label,sprintf('Orange slice along %c at fixed %c',v(2),v(1))};
    if g.dir~=0
        label='Counterclockwise';if g.dir<0,label='Clockwise';end
        heading={'Boundary of D',[label ' around each piece']};
        if isfield(g,'trace')
            heading={[label ' around D'],'Orange = travel   |   Dark arrows = F'};
            if len==0,heading{2}='Orange = travel   |   F is zero at samples';end
        end
    end
end
if ~isempty(g.centre)
    % Centre coordinates use physical x,y,z order even for a y,z projection.
    c=g.centre(ismember('xyz',names));
    args=num2cell(c);
    if numel(c)==3
        h=plot3(ax,args{:},'p');
    else
        h=plot(ax,args{:},'p');
    end
    set(h,'MarkerSize',16,'MarkerFaceColor',ink,'MarkerEdgeColor','w','LineWidth',1.2,'Tag','massCentre');
    heading{1}=[heading{1} '   |   Star = centre of mass'];
end
title(ax,heading,'Color',ink,'Interpreter','none');hold(ax,'off')
end

function boundaryArrowsVC6(ax,p,units,color)
% Orient in the physical x,y plane. Use screen proportions for arrowheads.
origin=p(1,:);p=(p-origin)./units;
arc=[0;cumsum(vecnorm(diff(p),2,2))];keep=[true;diff(arc)>0];L=arc(end);
if L<=0,return;end
d=min(.011,.025*L);a=(.09:.25:.84).'*L;
tip=interp1(arc(keep),p(keep,:),a+d);tail=interp1(arc(keep),p(keep,:),a-d);
for k=1:numel(a)
    u=tip(k,:)-tail(k,:);if norm(u)==0,continue;end
    w=[-u(2) u(1)];tri=origin+[tip(k,:);tail(k,:)+.65*w;tail(k,:)-.65*w].*units;
    patch(ax,tri(:,1),tri(:,2),color,'EdgeColor','w','LineWidth',.6);
end
end

function [r,g]=heightPagesVC6(r,g,regions,vars,fields,partials,totals)
% Plot f itself for a plate. For a solid, reuse the exact first integration
% from Working. Stacked layers over the same base add before sampling.
[a,order]=sort(g.names(1:2));uv=vars(1:2);
groups={1:numel(regions)};heights=fields;
if g.solid
    pending=true(size(regions));layers=cell(size(regions));
    for k=1:numel(regions)
        if ~pending(k),continue;end
        mask=cellfun(@(b)isequal(b(1:2,:),regions{k}(1:2,:)),regions);
        layers{k}=find(mask);pending(mask)=false;
    end
    layers=layers(~cellfun(@isempty,layers));
    groups=cellfun(@(idx)idx(1),layers,'UniformOutput',false);
    heights=cellfun(@(idx)simplify(sum(partials(idx))),layers,'UniformOutput',false);
end
extra=setdiff(symvar([heights{:}]),uv);factor=sym(1);unit='';
if isscalar(extra)
    per=cellfun(@(e)simplify(e/extra),heights,'UniformOutput',false);
    if ~any(has([per{:}],extra),'all')
        heights=per;factor=extra;unit=['/' tx(extra)];
    end
end
if ~isempty(extra) && isempty(unit)
    r.checks{end+1}='!Only the geometry is shown. Give numerical values to the remaining field parameters to plot the heights.';
    return
end
sheets=cell(size(groups));pages=cell(size(groups));
for m=1:numel(groups)
    idx=groups{m};eq=heights;
    p.names=a;p.solid=g.solid;p.dir=g.dir;p.patches=cell(size(idx));p.unit=unit;
    total=r.result;p.part='';p.axis='f';p.inner=g.names(2);p.outer=g.names(1);p.limits='';
    if g.solid
        total=sum(totals(layers{m}));eq=heights(m);p.axis='H';p.inner=g.names(3);
        if isscalar(layers{m})
            L=regions{idx}(3,:);
            p.limits=['_{' tx(L(1)) '}^{' tx(L(2)) '}'];
            if numel(p.limits)>62,p.limits='';end
        end
        pages{m}=['After integrating in ' p.inner ' - column totals'];
        if numel(groups)>1
            pages{m}=[pages{m} ' (' num2str(m) ')'];
            p.part=['_{' num2str(m) '}'];
        end
    elseif g.dir~=0
        pages{m}='3D curl and circulation';p.axis='c';
    else
        pages{m}='3D surface and signed volume';
    end
    p.value=tx(simplify(total/factor));p.expression='';
    if all(cellfun(@(e)isequal(e,eq{1}),eq)),p.expression=tx(eq{1});end
    for j=1:numel(idx)
        k=idx(j);h=g.parts{k};
        if g.solid
            U=h.low{1};V=h.low{2};e=eq{1};line=h.column;
        else
            % Reuse the sampled strip endpoints from the region view. Retain
            % the precise orange slice even at a noncentral maximum.
            n=(size(h.outline,1)-1)/2;
            keep=unique([1:2:n h.section]);u=h.outline(keep,1).';
            lo=h.outline(keep,2).';hi=h.outline(2*n+1-keep,2).';
            t=(1-cos(linspace(0,pi,65).'))/2;
            U=repmat(u,numel(t),1);V=lo+t*(hi-lo);V([1 end],:)=[lo;hi];
            e=eq{k};line=find(keep==h.section,1);p.fixed=u(line);
        end
        H=sampleDrawVC(e,uv,{U,V});
        if any(~isfinite(H),'all') || ~isequal(size(H),size(U))
            error('VC:Height','Nonfinite sample')
        end
        points={U V};p.patches{j}=struct('x',points{order(1)},'y',points{order(2)},'z',H,'line',line);
    end
    sheets{m}=p;
end
g.sheets=sheets;r.graphs=[r.graphs pages];
if g.solid
    r.checks{end+1}=['!Graph 3 plots H after integrating in ' g.names(3) '. For f = 1 this is thickness. For density it is mass per unit projected area. Integrate H over the base for the total.'];
    if numel(groups)>1,r.checks{end+1}='!Each different projection has its own page and subtotal. Add these once. Layers over identical bounds have already been combined.';end
elseif g.dir~=0
    r.checks{end+1}='!Graph 2 shows the curl Q_x - P_y over D. The orange outline is the base of each piece. Its signed volume gives counterclockwise work. Clockwise travel negates the total once.';
else
    r.checks{end+1}='!Graph 2 shows the surface over D. The orange slice follows the inner limits. A nonnegative height gives volume. A density gives mass.';
end
if ~isempty(unit)
    r.checks{end+1}=['!The height graph is per unit ' char(factor) '. Multiply its integral by ' char(factor) ' to recover the result.'];
end
if g.dir<0
    r.checks{end+1}='!The heights show the original curl for positive orientation. For clockwise travel, teal subtracts and red adds.';
else
    r.checks{end+1}='!Teal heights add and red heights subtract. The plot is sampled. The displayed integral comes from the calculation in Working.';
end
end

function curlTitleVC(ax,p,scale,ink)
% Display the actual curl for either orientation. Only W changes sign.
name=['c(x,y)' p.unit];caption=[name '=(Q_x-P_y)' p.unit];
if isempty(p.unit),caption='c(x,y)=Q_x-P_y';end
if ~isempty(p.expression) && numel(p.expression)<58 && ~contains(p.expression,'\begin')
    caption=[caption '=' p.expression];
end
direction='\mathrm{Counterclockwise}';sgn='';
if p.dir<0,direction='\mathrm{Clockwise}';sgn='-';end
w=['W' p.unit];result='';
if numel(p.value)<45 && ~contains(p.value,'\begin'),result=['=' p.value];end
formula=[w '=' sgn '\int\!\!\int_D c' p.unit '\,dA'];
make=@(a)['$' a '$'];
h=title(ax,{make(caption),make([direction '\qquad ' formula result])},...
    'Interpreter','latex','FontUnits','pixels','FontSize',round(16*scale),...
    'FontWeight','normal','Color',ink);
h.Units='pixels';limit=max(235,ax.OuterPosition(3)-30);
if h.Extent(3)>limit
    h.String={make(name),make([direction '\qquad ' w result])};
end
if h.Extent(3)>limit,h.String={make(direction),make(formula)};end
end

function drawHeightVC6(ax,scale,p,ink,blue,orange)
% The base is the plane of the remaining coordinates, even for dx or dy
% first. The upright axis in a column plot is a value, not a spatial axis.
set(ax,'Box','off','Projection','orthographic','SortMethod','depth');
lo=[Inf Inf 0];hi=[-Inf -Inf 0];rise=[0 0];peak=0;
for k=1:numel(p.patches)
    b=p.patches{k};pts=[b.x(:) b.y(:) b.z(:)];
    lo=min(lo,min(pts,[],1));hi=max(hi,max(pts,[],1));
    % Fit both slopes together. On triangles, x and y can be correlated.
    d=pts-mean(pts,1);
    if rank(d(:,1:2))==2
        rise=rise+(d(:,1:2)\d(:,3)).';
    end
    peak=max(peak,max(abs(pts(:,3))));
end
if peak==0,peak=1;end
for k=1:numel(p.patches)
    b=p.patches{k};X=b.x;Y=b.y;H=b.z;
    id=reshape(1:numel(X),size(X));
    ix=[id(1,:) id(2:end,end).' id(end,end-1:-1:1) id(end-1:-1:1,1).'];
    x=X(ix);y=Y(ix);z=H(ix);base=zeros(size(z));
    % A gridded footprint preserves curved and concave regions.
    surf(ax,X,Y,zeros(size(H)),'FaceColor',[.60 .75 .94],'FaceAlpha',.36,'EdgeColor','none');
    wall=[z;z];
    surf(ax,[x;x],[y;y],[base;z],heightColorsVC6(wall,peak),...
        'FaceColor','interp','FaceAlpha',.30,'EdgeColor','none');
    surf(ax,X,Y,H,heightColorsVC6(H,peak),'FaceColor','interp','FaceAlpha',.87,...
        'Tag','integralHeight','EdgeColor','none');
    % Sparse mesh makes curvature legible without obscuring a small plot.
    ir=unique(round(linspace(1,size(H,1),10)));ic=unique(round(linspace(1,size(H,2),10)));
    shade=.48*ink+.40;
    plot3(ax,X(:,ic),Y(:,ic),H(:,ic),'Color',shade,'LineWidth',.5);
    plot3(ax,X(ir,:).',Y(ir,:).',H(ir,:).','Color',shade,'LineWidth',.5);
    plot3(ax,x,y,z,'Color',ink,'LineWidth',1.35);
    if p.dir~=0
        plot3(ax,x,y,base,'Color',orange,'LineWidth',2.4,'Tag','curlBase');
        continue
    end
    plot3(ax,x,y,base,'Color',blue,'LineWidth',1.65);
    if p.solid
        i=b.line;
        plot3(ax,X([i i]),Y([i i]),[0 H(i)],'-o','MarkerSize',5,...
            'Color',orange,'MarkerFaceColor',orange,'LineWidth',3);
    else
        j=b.line;u=X(:,j);v=Y(:,j);w=H(:,j);zero=zeros(size(w));
        surf(ax,[u u],[v v],[zero w],'FaceColor',orange,'FaceAlpha',.32,'EdgeColor','none');
        plot3(ax,u,v,zero,'Color',orange,'LineWidth',2);
        plot3(ax,u,v,w,'Color',orange,'LineWidth',3);
        plot3(ax,u([1 end],[1 1]).',v([1 end],[1 1]).',[0 0;w(1) w(end)],'--','Color',orange,'LineWidth',1.6);
    end
end
s=hi-lo;s(s==0)=1;pad=[.07 .07 .08].*s;
xlim(ax,[lo(1)-pad(1),hi(1)+pad(1)]);ylim(ax,[lo(2)-pad(2),hi(2)+pad(2)]);
if lo(3)==hi(3),zlim(ax,[-1 1]);else,zlim(ax,[lo(3)-pad(3),hi(3)+pad(3)]);end
wide=max(s(1:2));pbaspect(ax,[max(s(1:2),.52*wide) .72*wide]);
az=-36;if rise(1)<0,az=36;end
if rise(2)<0,az=sign(az)*180-az;end
view(ax,az,29);
xlabel(ax,p.names(1));ylabel(ax,p.names(2));
args=['(' p.names(1) ',' p.names(2) ')'];
name=[p.axis args p.unit];value=['I' p.part p.unit '=' p.value];
zlabel(ax,['$' name '$'],'Interpreter','latex','FontSize',round(12*scale));
if p.dir~=0,curlTitleVC(ax,p,scale,ink);return;end
if ~p.solid,name=['z=' name];end
formula=name;
if ~isempty(p.expression) && numel(p.expression)<90 && ~contains(p.expression,'\begin')
    formula=[formula '=' p.expression];
end
if p.solid
    info=['$H' args '=\int' p.limits ' f(x,y,z)\,d' p.inner '$'];
else
    slice=['\mathrm{Orange\ slice\ along\ }' p.inner];
    if isscalar(p.patches)
        s=num2str(p.fixed,5);
        relation='=';if str2double(s)~=p.fixed,relation='\approx ';end
        slice=[slice '\ \mathrm{at}\ ' p.outer relation s];
    end
    info=['$' slice '\qquad z=0\ \mathrm{at\ the\ base}$'];
end
if hi(3)==0 && lo(3)<0,info='$\mathrm{Red\ heights\ subtract}$';
elseif lo(3)<0,info='$\mathrm{Teal\ adds,\ red\ subtracts}$';end
if numel(p.value)>60 || contains(p.value,'\begin'),value='';end
make=@(a,b)['$' a '\qquad ' b '$'];
h=title(ax,{make(formula,value),info},'Interpreter','latex','FontUnits','pixels',...
    'FontSize',round(16*scale),'FontWeight','normal','Color',ink);
h.Units='pixels';limit=max(240,ax.OuterPosition(3)-38);
if h.Extent(3)>limit
    if p.solid,info=['$H' args '=\int f\,d' p.inner '$'];
    elseif lo(3)>=0,info=['$' slice '$'];end
    h.String={make(formula,value),info};
end
if h.Extent(3)>limit
    if ~p.solid && lo(3)>=0,info=['$\mathrm{Orange\ slice\ along\ }' p.inner '$'];end
    h.String={make(name,value),info};
end
if h.Extent(3)>limit,h.String={['$' name '$'],['$' value '$']};end
end

function rgb=heightColorsVC6(z,peak)
% Same colour scale for the entire region. Sign is measured from zero.
a=sqrt(abs(z)/peak);rgb=zeros([size(z) 3]);pos=[0 .39 .38];neg=[.76 .16 .17];
for j=1:3
    target=pos(j)*ones(size(z));target(z<0)=neg(j);
    target(z==0)=.92;
    rgb(:,:,j)=.92+(target-.92).*(.28+.72*a);
end
end


function s=surfaceFormVC7(s,id)
s.lecture='VC7';s.pairs=[];
field='Vector field [P,Q,R]';box='Box limits in x, y, z';mine='Your result (optional)';
dir={'Outward','Inward'};demoBox='0 <= x <= 2, -1 <= y <= 2, 1 <= z <= 3';
limits='For example 0 <= x <= 2, abs(y) <= 1, 0 <= z <= 3. Use a smooth field and constant limits on each axis.';
switch id
    case 14
        s.operatorTex='I=\int\!\!\int_S f\,dS\quad\Phi=\int\!\!\int_S\mathbf F\cdot\mathbf n\,dS';
        s.labels={'Scalar f or vector [P,Q,R]','Surface, e.g. z=x+y or [u,v,u*v]','Bounds, outer variable first','Normal',mine};
        s.heights=[48 45 64 34 34];s.choices={[],[],[],{'Positive','Negative'},[]};
        s.hint='Use 1 for surface area or f for weighted area. A vector [P,Q,R] gives flux through S. The normal sets its sign. Presets replace all inputs.';
        s.note='For z=x+y try 0 <= x <= 1, x <= y <= 2. For [u,v,u*v] give u,v bounds. Positive points toward the solved axis or along r_u cross r_v. Scalar integrals ignore the sign.';
        s.presets={'Flux through a graph','Area of a patch','Flux on a cylinder'};
        s.examples={{'[x,2*y,z]','z=2+x-y','0 <= x <= 2, 0 <= y <= x','Positive',''},...
            {'1','[u,v,u+2*v]','0 <= u <= 2, 0 <= v <= 3','Positive',''},...
            {'[x,y,0]','[2*cos(u),2*sin(u),v]','0 <= u <= 2*pi, 0 <= v <= 3','Positive',''}};
    case 15
        s.operatorTex=boxTheoremVC7(false);
        s.labels={field,box,'Normals',mine};s.heights=[54 80 34 34];s.choices={[],[],dir,[]};
        s.hint='Gauss'' theorem (divergence theorem). Compare flux through a closed box with divergence integrated inside. Presets replace all inputs.';
        s.note=[limits ' Inward reverses the total flux.'];
        s.presets={'Gauss - closed box','Gauss - inward flux'};
        s.examples={{'[x^2,y*z,z]',demoBox,'Outward',''},...
            {'[x+y,y,z^2]','abs(x) <= 1, 0 <= y <= 3, 0 <= z <= 2','Inward',''}};
    case 16
        s.operatorTex=boxTheoremVC7(true);
        s.labels={field,box,'Missing face','Normals',mine};s.heights=[54 72 34 34 34];s.pairs=3;
        faces={'z max','z min','x min','x max','y min','y max'};s.choices={[],[],faces,dir,[]};
        s.hint='Stokes extends Green to 3D. Circulation along the rim equals flux of curl through the open surface. Presets replace all inputs.';
        s.note=[limits ' Choose the omitted face by its fixed coordinate. Normals on the other faces set the rim direction.'];
        s.presets={'Stokes - open top','Stokes - open side'};
        s.examples={{'[-y,x,z*x]',demoBox,'z max','Outward',''},...
            {'[z,x,y]','0 <= x <= 3, 0 <= y <= 2, abs(z) <= 1','x min','Inward',''}};
end
s.demo=s.examples{1};
end

function r=solveVC7(id,mode,v,preview,s)
r.mode=mode;r.status='Preview';r.result=[];r.target=[];r.direct=[];
r.answer={};r.working={};r.checks={};r.plot=[];r.graphs={};r.reuse=cell(0,2);
r.inputWarning=s.inputWarning(v);r.q=[sym('x') sym('y') sym('z')];q=r.q;
patchMode=id==14;stokes=id==16;miss=0;
for j=1:numel(v)
    options=s.choices{j};
    if isempty(options),continue;end
    if isempty(v{j}),v{j}=options{1};end
    k=find(strcmpi(v{j},options),1);
    if isempty(k),error('VC:Option','Check the choice for %s.',s.labels{j});end
    v{j}=options{k};
end
orientation=v{end-1};sgn=1-2*ismember(orientation,{'Negative','Inward'});
r.orientation=orientation;
if ~patchMode && contains(v{1},{'<','>','|','≤','≥'})
    error('VC:Smooth','The theorem requires continuous first partials. Check each region and any interfaces separately.');
end
r.pieces=[];
if patchMode && contains(v{1},{'<','>','|','≤','≥'})
    [f,source,~,data]=fieldVC(v{1},11);rows={};mark='f';
    if ~isscalar(f),mark='\mathbf F';end
    for j=1:numel(source)
        rows=[rows echoVC(mark,source{j},data.values{j}) data.regions(j)]; %#ok<AGROW>
    end
    rows{end+1}='!Gaps are zero unless an otherwise row is given.';
    r.pieces=data;
else
    [f,rows]=lineFieldVC(v{1},5,q);
end
r.field=f;
if ~(numel(f)==3 || (patchMode&&isscalar(f)))
    error('VC:Field','Enter three components in x,y,z order, e.g. [x,y,0]. A scalar is allowed for Surface integral.');
end
[mine,guess]=optionalVC(v{end},'Your answer');
r.preview=[{'#What MATLAB read'} rows];
if patchMode
    [R,uv,vars,parts,geometry]=geometryVC7(v{2},v{3},q);
    if isequal(uv,[sym('u') sym('v')])&&any(ismember(symvar(f),uv))
        error('VC:Field','Use x,y,z for the field. The surface map supplies the u,v substitution.');
    end
    r.surface=R;r.parameters=uv;
    if isscalar(f),orientation='Scalar area element. Orientation has no effect.';else,orientation=[orientation ' normal.'];end
    r.preview=[r.preview geometry {['!' orientation]}];
else
    vars=q;[parts,~,bounds]=regionsVC6(v{2},vars);
    if numel(parts)~=1||~isempty(intersect(symvar(parts{1}),q))
        error('VC:Box','Use one rectangular box. For variable limits use Triple integral and Surface integral separately.');
    end
    b=parts{1};
    if any(isAlways(b(:,1)>=b(:,2),'Unknown','false'))
        error('VC:Box','Every box dimension must have positive width.');
    end
    desc=['!' orientation ' normals on all six faces.'];
    if stokes
        miss=find(strcmp(v{3},{'x min','x max','y min','y max','z min','z max'}));
        desc=['!Open at ' v{3} '. ' orientation ' normals on the five remaining faces. The right-hand rule fixes the rim.'];
    end
    r.missingFace=miss;
    r.preview=[r.preview {desc} bounds];
end
r.regions=parts;r.variables=vars;
if ~isempty(mine) && (~isscalar(mine)||~isempty(intersect([q vars],symvar(mine))))
    error('VC:Answer','Check the final scalar value after integrating out all coordinates.');
end
r.preview=[r.preview guess];if preview,return;end
B=vertcat(parts{:});ids=unique([q vars reshape(symvar([f mine B(:).']),1,[])],'stable');
if patchMode,ids=unique([ids reshape(symvar(R),1,[])],'stable');end
old=assumptions(ids);restore=onCleanup(@()restoreVC(ids,old));
for j=1:numel(ids),assume(ids(j),'real');end
checkSlicesVC6(vars,parts);r.status='Calculated';
r.checks={'#Domain and orientation','!Keep original restrictions, including cancelled factors. Check the entire region. Parameter values must give real, finite, ordered bounds.'};
if patchMode
    r=surfaceIntegralVC7(r,sgn);
elseif ~wholeSpaceVC6(v{1})
    r.status='Check domain';
    r.answer={'!Check the original field before applying the theorem. Smoothness is unconfirmed. No equality has been assumed.'};
    if stokes
        r.working={'#Test the domain','!Check continuous first partials near the retained faces and rim. For separate calculations use Line integrals and Surface integral.'};
    else
        r.working={'#Test the domain','!Check continuous first partials throughout the solid and near its boundary. A pole inside can invalidate Gauss even for zero divergence.'};
    end
    r.checks{end+1}='!The automatic test is conservative. A denominator or restricted function can require a manual check even when smooth here.';
    r=boxGraphVC7(r,b,miss,sgn);return
else
    r=boxSolveVC7(r,b,miss,sgn);
end
if ~isempty(mine)&&~isempty(r.target),r=checkVC(mine,r);end
end

function [R,uv,vars,parts,rows]=geometryVC7(raw,bounds,q)
graph=regexp(raw,'^\s*([xyz])\s*=\s*(.+)$','tokens','once');
if ~isempty(graph)
    j=find('xyz'==graph{1});[height,src]=entryVC(graph{2},'Height');
    if ~isscalar(height)||has(height,q(j)),error('VC:Surface','Solve the graph for one coordinate, e.g. z=x*y.');end
    R=q;R(j)=height;uv=q(mod([j j+1],3)+1);
    rows=echoVC(graph{1},src,height);
    rows{end+1}=['!Positive normal points toward increasing ' graph{1} '.'];
else
    [R,src]=entryVC(raw,'Surface');uv=[sym('u') sym('v')];
    if numel(R)~=3 || ~isempty(intersect(symvar(R),q))
        error('VC:Surface','Use z=x+y, y=x*z, x=y+z or a three-component map in u,v.');
    end
    rows=echoVC('\mathbf r(u,v)',src,R);
end
% Keep the normal order independent of the order of integration.
vars=uv;
if ~isempty(bounds)&&~startsWith(bounds,'[')
    item=regexp(replace(bounds,{'≤','≥'},{'<=','>='}),'^[^,;\r\n]+','match','once');
    first=regexp(item,'(?:[<>]=?\s*|abs\s*\(\s*|^)([xyzuv])\s*(?=[<>)|=])','tokens','once');
    if ~isempty(first)&&strcmp(first{1},char(uv(2))),vars=fliplr(uv);end
elseif strcmp(char(uv(1)),'z')
    vars=fliplr(uv);
end
[parts,~,L]=regionsVC6(bounds,vars);
rows=[rows {['!Outer to inner bounds in ' char(vars(1)) ', ' char(vars(2)) ' order.']} L];
end

function r=surfaceIntegralVC7(r,sgn)
f=r.field;uv=r.parameters;R=r.surface;vars=r.variables;
a=char(uv(1));b=char(uv(2));U=diff(R,uv(1));V=diff(R,uv(2));
N=simplify(cross(U,V));if zeroVC(N),error('VC:Surface','This map has zero area everywhere. Check both independent variables.');end
r.working=[{'#Parametrize the surface','!Differentiate the position in the stated order. The cross product already includes the area scale.'} ...
    resultVC('\mathbf r',R) resultVC(['\mathbf r_' a],U) resultVC(['\mathbf r_' b],V) ...
    resultVC(['\mathbf N=\mathbf r_' a '\times\mathbf r_' b],N)];
along=atVC(f,r.q,R);d=['\,d' char(vars(2)) '\,d' char(vars(1))];
if isscalar(f)
    jac=simplify(sqrt(sum(N.^2)));g=simplify(along*jac);
    r.working=[r.working {'#Scalar area element',...
        ['I=\int\!\!\int_S f\,dS=\int\!\!\int_D f(\mathbf r)\|\mathbf N\|' d],...
        ['dS=\|\mathbf N\|' d],['\|\mathbf N\|=' tx(jac)],...
        ['f(\mathbf r)=' tx(along)],['g=f(\mathbf r)\|\mathbf N\|=' tx(g)]}];
    label='I';N=[];
    note='!The scalar uses true surface area. Reversing the orientation leaves the integral unchanged.';
    r.jacobian=jac;
else
    N=sgn*N;g=simplify(sum(along.*N));
    r.working=[r.working {'#Oriented flux',...
        ['\Phi=\int\!\!\int_S\mathbf F\cdot\mathbf n\,dS=\int\!\!\int_D \mathbf F(\mathbf r)\cdot\mathbf N_{\rm chosen}' d],...
        ['d\mathbf S=' chooseVC7(sgn>0,'','-') '\mathbf N' d]} ...
        resultVC('\mathbf F(\mathbf r)',along) resultVC('\mathbf N_{\rm chosen}',N) ...
        resultVC('g=\mathbf F(\mathbf r)\cdot\mathbf N_{\rm chosen}',g)];
    label='\Phi';note='!Flux counts signed crossings. A tangential field contributes zero. Reversing the normal changes the sign.';
    r.reuse={'Oriented area vector',N};
end
r.normal=N;r.integrand=g;
% When a piece boundary is already a parameter line, show the split
% explicitly. Otherwise integrate the pulled-back piecewise expression.
data=r.pieces;
if ~isempty(data) && any(ismember(vars,sym(data.axis)))
    for j=1:numel(data.values)
        h=atVC(data.values{j},r.q,R);
        if isscalar(h),h=h*jac;else,h=sum(h.*N);end
        data.values{j}=simplify(h);
    end
    r.working{end+1}='!Split the parameter domain at each change of formula. Integrate each strip once.';
else
    data=[];
end
[parts,fields]=splitFieldVC6(vars,r.regions,g,data);
[val,L]=nestedVC6(fields,vars,parts);
r.working=[r.working L resultVC(label,val)];r.result=val;r.target=val;
r.answer=[resultVC(label,val) {note} resultVC('g',g) {['!Integrate g in ' char(vars(2)) ' then ' char(vars(1)) '.']}];
r.reuse=[{'Result',val;'Surface integrand',g};r.reuse];
r.checks{end+1}='!Check that the map covers the surface once, with nonzero cross product in the interior. Use disjoint regions. Split at any changes of formula.';
r=patchGraphVC7(r,R,vars,r.regions,N);
end

function tex=boxTheoremVC7(stokes)
if stokes
    tex='\oint_C\mathbf F\cdot d\mathbf r=\int\!\!\int_S(\nabla\times\mathbf F)\cdot\mathbf n\,dS';
else
    tex='\int\!\!\int_{\partial V}\mathbf F\cdot\mathbf n\,dS=\int\!\!\int\!\!\int_V\nabla\cdot\mathbf F\,dV';
end
end

function r=boxSolveVC7(r,b,miss,sgn)
% Only the geometry is shared. Each side is integrated from the field.
F=r.field;q=r.q;letters='xyz';[D,C,J]=firstOperatorsVC(F,q);
if miss
    H=C;name='\mathbf C';r.curl=C;
    r.working=[{'#Stokes'' theorem','!Assume continuous first partials near the oriented faces and rim. Adjacent edges cancel in pairs. Only the rim remains.',...
        boxTheoremVC7(true)} ...
        curlStepsVC(F,q,C,'\mathbf F')];
    r.reuse={'Curl field',C;'Vector field',F};
else
    H=F;name='\mathbf F';r.divergence=D;
    r.working={'#Gauss'' theorem','!Check continuous first partials throughout the solid and near all faces. The divergence gives net outward flux per unit volume.',...
        boxTheoremVC7(false),...
        '!The normal in this formula points outward. For inward flux reverse the sign after integration.',...
        '\nabla\cdot\mathbf F=P_x+Q_y+R_z'};
    for j=1:3
        r.working{end+1}=['\partial_' letters(j) '\left(' tx(F(j)) '\right)=' tx(J(j,j))];
    end
    r.working{end+1}=['\nabla\cdot\mathbf F=' tx(D)];
    [volume,L]=nestedVC6({D},q,{b},'\Phi_{\rm out}');r.working=[r.working L];
    r.volume=volume;r.reuse={'Divergence',D;'Vector field',F};
    if sgn<0
        r.working=[r.working {'!For inward flux, negate the volume result once.',...
            ['\Phi_{\rm in}=-\left(' tx(volume) '\right)=' tx(-volume)]}];
    end
end
r.working=[r.working {'#Orient the faces',['!' r.orientation ' normals. For outward orientation use minus on a lower face and plus on an upper face. Reverse both signs for inward.'],...
    '!Fix one coordinate on each face. Project onto its normal and integrate over the other two coordinates.',...
    ['I_k=\int\!\!\int_{S_k}' name '\cdot\mathbf n\,dS']}];
if miss,r.working{end+1}='\mathbf C=\nabla\times\mathbf F';end
faces=setdiff(1:6,miss);values=sym(zeros(1,numel(faces)));r.faceIDs=faces;
for k=1:numel(faces)
    face=faces(k);j=ceil(face/2);side=2-mod(face,2);signFace=sgn*(2*side-3);
    fixed=b(j,side);normal=sym([0 0 0]);normal(j)=signFace;
    other=setdiff(1:3,j);u=other(1);v=other(2);
    g=signFace*atVC(H(j),q(j),fixed);
    partial=definiteVC7(g,q(v),b(v,1),b(v,2));
    values(k)=definiteVC7(partial,q(u),b(u,1),b(u,2));
    nameI=sprintf('I_{%d}',k);
    faceWork=iteratedWorkVC(nameI,q(other),b(other,:),[values(k) partial g]);
    r.working=[r.working {sprintf('#Face %d - %s %s',k,letters(j),chooseVC7(side==1,'min','max')),...
        [letters(j) '=' tx(fixed) ',\quad\mathbf n=' vecVC(normal)],...
        [name '\cdot\mathbf n=' tx(g)],...
        ['dS=d' letters(v) '\,d' letters(u)]} faceWork];
end
r.faceFlux=values;total=simplify(sum(values));
r.working=[r.working sumVC7('Face fluxes','I','\Phi_S',values,total)];
if miss
    [r,direct]=rimVC7(r,b,miss,sgn);
    value=total;left='W_C';right='\Phi_{\rm curl}';
    note='!The rim measures circulation. Reversing all normals reverses travel and both signed results.';
else
    direct=total;value=sgn*volume;left='\Phi_S';right='\Phi_{\rm Gauss}';
    note='!Flux is signed. Zero net flux can include substantial flow in and out.';
end
r.direct=direct;r.result=value;delta=simplify(direct-value);
r.answer=[resultVC(left,direct) resultVC(right,value)];
r.checks=[r.checks {'#Compare independent integrals',['\Delta=' left '-' right '=' tx(delta)]}];
if zeroVC(delta)
    r.target=value;
    r.answer{end+1}='!The two independent calculations agree exactly.';
    r.reuse=[{'Result',value};r.reuse];
else
    r.status='Inconclusive';r.result=[];
    r.answer{end+1}='!Equality was not established. Recheck the field, orientation, bounds and domain.';
end
r.answer{end+1}=note;
r.working=[r.working {'#Compare the two sides'} r.answer];
r=boxGraphVC7(r,b,miss,sgn);
end

function [r,total]=rimVC7(r,b,miss,sgn)
% Positive cyclic coordinate pairs have cross product +e_j.
j=ceil(miss/2);side=2-mod(miss,2);other=mod([j j+1],3)+1;
if sgn*(2*side-3)>0,other=fliplr(other);end
idx=ones(5,3);idx(:,j)=side;idx([2 3],other(1))=2;idx([3 4],other(2))=2;
P=sym(zeros(5,3));
for k=1:3,P(:,k)=b(k,idx(:,k)).';end
r.rim=P;r.working=[r.working {'#Induced rim direction',...
    '!Follow the right-hand rule on the retained faces. The omitted face would traverse the shared edges in reverse.',...
    '!Use the original field. The displacement is a small step along the edge. Fixed coordinates give zero displacement in those directions.',...
    'd\mathbf r=(dx,dy,dz),\qquad\mathbf F=(P,Q,R)',...
    '\mathbf F\cdot d\mathbf r=P\,dx+Q\,dy+R\,dz'}];
edges=sym(zeros(1,4));q=r.q;letters='xyz';
for k=1:4
    a=P(k,:);c=P(k+1,:);j=find(idx(k,:)~=idx(k+1,:));fixed=setdiff(1:3,j);
    path=a;path(j)=q(j);
    along=atVC(r.field,q(fixed),a(fixed));
    g=along(j);
    edges(k)=definiteVC7(g,q(j),a(j),c(j));
    edgeWork=iteratedWorkVC(sprintf('W_{%d}',k),q(j),[a(j) c(j)],[edges(k) g]);
    r.working=[r.working {sprintf('#Rim edge %d - vary %s',k,letters(j)),...
        [vecVC(a) '\longrightarrow' vecVC(c)]} ...
        rimStepsVC7(path,q(j),j,r.field,along,idx(k,j)==2) edgeWork];
end
r.edgeWork=edges;total=simplify(sum(edges));
r.working=[r.working sumVC7('Rim circulation','W','W_C',edges,total)];
end

function rows=rimStepsVC7(path,p,j,field,along,decreasing)
% Use the varying coordinate itself. Reverse travel changes the bounds only.
components='PQR';ds={'0','0','0'};ds{j}=['d' char(p)];
terms={'P\cdot 0','Q\cdot 0','R\cdot 0'};terms{j}=[components(j) '\,' ds{j}];
rows=[fixedStepsVC(path,p) {...
    ['d\mathbf r=(dx,dy,dz)=\left(' strjoin(ds,', ') '\right)']} ...
    resultVC('\mathbf F(x,y,z)',field) resultVC(['\mathbf F' vecVC(path)],along) {...
    ['\mathbf F\cdot d\mathbf r=' strjoin(terms,'+')],...
    ['=' components(j) vecVC(path) '\,' ds{j} '=\left(' tx(along(j)) '\right)\,' ds{j}]}];
if zeroVC(along(j))
    rows{end+1}='!The field has no component along this edge, so its work is zero.';
elseif decreasing
    rows{end+1}='!The limits run from the start to the end of the edge. They already account for the negative direction.';
end
end

function V=definiteVC7(g,x,a,b)
if has(g,x),V=simplify(int(g,x,a,b));else,V=simplify(g*(b-a));end
if hasUnresolvedVC6(V,x)||contains(char(V),{'NaN','Inf','undefined','infinity'}) || ...
        (isempty(symvar(V))&&~realFiniteVC(V))
    error('VC:Integral','No finite closed form in %s. Check the original integrand, domain and limits.',char(x));
end
end

function L=sumVC7(title,letter,label,v,total)
L={['#' title]};
for j=1:numel(v),L{end+1}=[letter '_{' num2str(j) '}=' tx(v(j))];end %#ok<AGROW>
L{end+1}=[label '=\sum_{i=1}^{' num2str(numel(v)) '}' letter '_i=' tx(total)];
end

function s=chooseVC7(tf,a,b)
s=a;if ~tf,s=b;end
end

function r=boxGraphVC7(r,b,miss,sgn)
% Coordinates in cyclic order give a positive normal on each upper face.
if ~isempty(symvar(b))
    r.checks{end+1}='!Use numerical box limits for a 3D view of the faces.';
    return
end
b=double(b);w=diff(b,1,2);
if ~isreal(b)||any(~isfinite(b),'all')||any(w<=0),return;end
g.faces=cell(0,3);g.normals=zeros(0,6);g.rim=[];g.view=[34 25];g.box=true;
name='Outward';if sgn<0,name='Inward';end
g.heading={'Closed surface S',[name ' normals n in blue']};
for face=1:6
    j=ceil(face/2);side=2-mod(face,2);d=sgn*(2*side-3);
    k=mod(j,3)+1;m=mod(k,3)+1;
    p=ones(4,3);p(:,j)=side;p([2 3],k)=2;p([3 4],m)=2;
    for a=1:3,p(:,a)=reshape(b(a,p(:,a)),[],1);end
    if face==miss
        % Outward faces induce the reverse of the omitted face's loop.
        if isfield(r,'rim')
            g.rim=double(r.rim); % Start at the same corner as Working.
        else
            if d>0,p=p([1 4 3 2],:);end
            g.rim=p([1:4 1],:);
        end
        views=[-56 22;56 22;32 22;148 22;34 -49;34 49];
        g.view=views(face,:);
        continue
    end
    g.faces(end+1,:)=num2cell(p,1);
    arrow=zeros(1,3);arrow(j)=.24*d*w(j);
    g.normals(end+1,:)=[mean(p,1) arrow];
end
if miss
    g.heading={'Surface S and oriented rim C',[name ' normals in blue, rim direction in orange']};
    r.checks{end+1}='!Trace the orange rim C from the dark dot. Its direction is opposite to the loop induced by the missing face with the same normal convention.';
else
    r.checks{end+1}='!Compare the blue arrows on opposite faces. A positive component of F contributes opposite signs on those faces.';
end
r.graphs=g.heading(1);
% Every bar is an integral. No local flux density is inferred from a face total.
if isfield(r,'faceFlux') && ~isempty(r.result)
    vals=r.faceFlux;
    if miss,vals=[vals r.edgeWork];end
    if isempty(symvar([vals r.result r.direct])) && realFiniteVC([vals r.result r.direct])
        g.values=double(vals);g.ids=r.faceIDs;
        if any(g.values~=0)
            if miss
                g.sumLabels={['Faces     Curl flux ' totalLabelVC7(r.result)],...
                    ['Rim     Circulation ' totalLabelVC7(r.direct)]};
                r.graphs{2}='Curl flux and rim circulation';
                r.checks{end+1}='!Sum the faces and rim edges separately. Each group gives the same total. Edge 1 starts at the dark dot. The sign beside the axis is the travel direction.';
            else
                g.sumLabels={['Net flux of F ' totalLabelVC7(r.direct)],...
                    [name ' normals']};
                r.graphs{2}='Flux through each face';
                r.checks{end+1}='!Each bar is net flux through one whole face. Opposite signs can cancel even when the flow is large.';
            end
        elseif miss
            g.heading{1}='Every face and edge integral is zero';
        else
            g.heading{1}='Net flux is zero on each face';
        end
    end
end
r.plot=@(ax,page,scale)drawSurfaceVC7(ax,scale,g,page);
end

function s=totalLabelVC7(value)
x=double(value);digits=sprintf('%.5g',x);
if str2double(digits)==x && numel(tx(value))<=7
    s=['= ' digits];
else
    s=[char(8776) ' ' digits];
end
end

function drawTotalsVC7(ax,g,scale,ink,teal)
% Edge order is the same as in Working. Grouping and the separate totals
% distinguish two equal calculations from a sum of all nine contributions.
labels={'x min','x max','y min','y max','z min','z max'};labels=labels(g.ids);
v=g.values;pos=1:numel(v);peak=max(abs(v));red=[.77 .16 .16];gray=[.46 .5 .54];
if ~isempty(g.rim)
    delta=diff(g.rim);xyz='xyz';pos(6:9)=7:10;
    for k=1:4
        [~,dim]=max(abs(delta(k,:)));dir='+';if delta(k,dim)<0,dir='-';end
        labels{5+k}=sprintf('Edge %d (%s%c)',k,dir,xyz(dim));
    end
    yline(ax,6,':','Color',gray,'LineWidth',1.2);
end
colors=repmat(gray,numel(v),1);
colors(v>0,:)=repmat(teal,nnz(v>0),1);
colors(v<0,:)=repmat(red,nnz(v<0),1);
bars=barh(ax,pos,v,.57,'FaceColor','flat','EdgeColor','none','Tag','signedTotals');
bars.CData=colors;
set(ax,'YDir','reverse','YGrid','off','YTick',pos,'YTickLabel',labels,...
    'TickLabelInterpreter','none','FontSize',round(12*scale),'TickLength',[0 0]);
ylim(ax,[.35 pos(end)+.65]);xlim(ax,[min([0 v])-.12*peak max([0 v])+.12*peak]);
xline(ax,0,'-','Color',gray);
if any(v==0)
    plot(ax,zeros(1,nnz(v==0)),pos(v==0),'o','MarkerSize',5,...
        'MarkerFaceColor',gray,'MarkerEdgeColor','white','Tag','zeroTotal');
end
xlabel(ax,'Signed contribution     (grey dot = zero)','Color',ink);
title(ax,g.sumLabels,'Color',ink,'Interpreter','none','FontUnits','pixels',...
    'FontSize',round(15*scale),'FontWeight','bold');
end

function r=patchGraphVC7(r,R,vars,parts,N)
% Use the exact same nested bounds as the integral, even on curved patches.
if ~all(ismember(symvar([R(:);N(:);reshape(vertcat(parts{:}),[],1)]),vars))
    r.checks{end+1}='!Use numerical values for surface and bound parameters to see the graph.';
    return
end
try
    g.box=false;g.view=[34 26];g.faces=cell(numel(parts),3);g.normals=[];g.rim=[];
    g.heading={'Surface S','Grid follows the two surface parameters'};
    grids=cell(size(parts));
    t=(1-cos(linspace(0,pi,57)))/2;idx=[15 43];
    if numel(parts)>3,idx=29;end
    lo=inf(1,3);hi=-lo;
    for k=1:numel(parts)
        b=parts{k};u=double(b(1,1))+t*double(b(1,2)-b(1,1));
        u([1 end])=double(b(1,:));
        a=sampleDrawVC(b(2,1),vars(1),{u});c=sampleDrawVC(b(2,2),vars(1),{u});
        if any(~isfinite([u a c]))||any(c<a-64*eps(max(abs([a c])))),error('VC:Graph','Invalid slice');end
        U=repmat(u,numel(t),1);V=a+t.'*(c-a);V([1 end],:)=[a;c];
        for j=1:3
            v=sampleDrawVC(R(j),vars,{U,V});
            if any(~isfinite(v),'all'),error('VC:Graph','Nonfinite surface');end
            lo(j)=min(lo(j),min(v,[],'all'));hi(j)=max(hi(j),max(v,[],'all'));
            g.faces{k,j}=v;
        end
        grids{k}={U,V};
        if isempty(N),continue;end
        p=zeros(numel(idx)^2,6);
        for j=1:3
            v=g.faces{k,j}(idx,idx);p(:,j)=v(:);
            v=sampleDrawVC(N(j),vars,{U(idx,idx),V(idx,idx)});p(:,j+3)=v(:);
        end
        len=vecnorm(p(:,4:6),2,2);keep=isfinite(len)&len>0;
        p(keep,4:6)=p(keep,4:6)./len(keep);
        g.normals=[g.normals;p(keep,:)];
    end
    span=max(hi-lo);if ~isfinite(span)||span<=0,return;end
    if ~isempty(g.normals)
        g.heading={'Oriented surface S','Blue arrows show the normal direction n'};
        % Show an oriented patch obliquely from its normal side when
        % the normals largely agree. Otherwise retain the overview.
        n=mean(g.normals(:,4:6),1);
        if norm(n)>.75
            if hypot(n(1),n(2))>.1,g.view(1)=atan2d(n(1),-n(2))+55;end
            if n(3)<0,g.view(2)=-g.view(2);end
        end
        g.normals(:,4:6)=.18*span*g.normals(:,4:6);
        r.checks{end+1}='!Check that the arrows point to the requested side of S. Their length is for display only.';
    else
        r.checks{end+1}='!Check the extent of S. The grid follows the parameter lines, so its cells can have different areas.';
    end
    % Colour the field per unit of *physical* area, independently of
    % sampling density in parameter space. A failed sample keeps the mesh.
    g.density={};g.peak=0;
    try
        if isempty(N)
            density=atVC(r.field,r.q,R);
            if ~isequal(density,sym(1))
                g.quantity='Scalar field f on S';
            end
        else
            density=simplify(r.integrand/sqrt(sum(N.^2)));
            g.quantity=['Flux per unit area F ' char(183) ' n'];
        end
        if isfield(g,'quantity') && all(ismember(symvar(density),vars))
            vals=cell(size(parts));
            for k=1:numel(parts)
                vals{k}=sampleDrawVC(density,vars,grids{k});
                if any(~isfinite(vals{k}),'all'),error('VC:Graph','Nonfinite density');end
                g.peak=max(g.peak,max(abs(vals{k}),[],'all'));
            end
            g.density=vals;
            if isempty(symvar(density))
                g.heading{1}=[g.quantity ' ' totalLabelVC7(density)];
            else
                g.heading{1}=['Colour shows ' lower(g.quantity(1)) g.quantity(2:end)];
            end
            if isempty(N)
                g.heading{2}='Teal positive, red negative, grey zero';
            else
                g.heading{2}='Blue arrows show the chosen normal';
            end
            r.checks{end+1}='!Teal is positive, red is negative and grey is zero. Colour shows the value per unit of physical area. The mesh follows the surface parameters.';
        end
    catch
        g.density={};
    end
    r.graphs=g.heading(1);r.plot=@(ax,page,scale)drawSurfaceVC7(ax,scale,g,page);
catch
    r.checks{end+1}='!Could not sample this surface on a real, finite grid. Check the domain and bounds.';
end
end

function drawSurfaceVC7(ax,scale,g,page)
colorbar(ax,'off');cla(ax,'reset');hold(ax,'on');grid(ax,'on');
ink=[.10 .18 .27];teal=[0 .39 .38];blue=[.09 .30 .75];orange=[.87 .30 .04];
set(ax,'Color','white','XColor',ink,'YColor',ink,'ZColor',ink,'FontUnits','pixels',...
    'FontSize',round(13*scale),'GridAlpha',.15,'Box','off','Projection','orthographic');
if page==2,drawTotalsVC7(ax,g,scale,ink,teal);hold(ax,'off');return;end
if ~g.box && ~isempty(g.density)
    peak=g.peak;if peak==0,peak=1;end
    colormap(ax,interp1([-1 0 1],[.77 .16 .16;.86 .88 .9;teal],linspace(-1,1,257)));
    clim(ax,[-peak peak]);
    values=vertcat(g.density{:});
    if max(values,[],'all')>min(values,[],'all')
        cb=colorbar(ax);cb.Color=ink;
    end
end
for k=1:size(g.faces,1)
    if g.box
        patch(ax,g.faces{k,:},[.32 .74 .69],'FaceAlpha',.18,'EdgeColor',teal,'LineWidth',1.25);
    else
        x=g.faces{k,1};y=g.faces{k,2};z=g.faces{k,3};j=1:7:size(x,1);
        if isempty(g.density)
            surf(ax,x,y,z,'FaceColor',[.38 .77 .73],'FaceAlpha',.65,'EdgeColor','none');
        else
            surf(ax,x,y,z,g.density{k},'FaceColor','interp','FaceAlpha',.87,...
                'EdgeColor','none','Tag','surfaceDensity');
        end
        plot3(ax,x(:,j),y(:,j),z(:,j),'Color',teal,'LineWidth',.6);
        plot3(ax,x(j,:).',y(j,:).',z(j,:).','Color',teal,'LineWidth',.6);
    end
end
if ~isempty(g.normals)
    a=num2cell(g.normals,1);
    arrows=quiver3(ax,a{:},0,'Color',blue,'MaxHeadSize',.65,'LineWidth',2,'Tag','surfaceNormals');
    if ~g.box
        % A flat quiver head can disappear edge-on. A short cone keeps the
        % normal direction legible when rotating an equal-scale patch.
        arrows.ShowArrowHead='off';
        ring=linspace(0,2*pi,13).';
        for j=1:size(g.normals,1)
            base=g.normals(j,1:3);v=g.normals(j,4:6);
            circle=base+.67*v+.105*norm(v)*[cos(ring) sin(ring)]*null(v).';
            faces=[ones(12,1) (2:13).' (3:14).'];
            patch(ax,'Vertices',[base+v;circle],'Faces',faces,'FaceColor',blue,...
                'EdgeColor','none','Tag','normalTip');
            plot3(ax,circle(:,1),circle(:,2),circle(:,3),'w-','LineWidth',.75);
        end
    end
end
if ~isempty(g.rim)
    p=g.rim;plot3(ax,p(:,1),p(:,2),p(:,3),'Color',orange,'LineWidth',1.7);
    plot3(ax,p(1,1),p(1,2),p(1,3),'o','MarkerSize',7,'MarkerEdgeColor','white','MarkerFaceColor',ink);
    d=diff(p);a=num2cell([p(1:4,:)+.30*d .40*d],1);
    quiver3(ax,a{:},0,'Color',orange,'MaxHeadSize',.65,'LineWidth',3,'Tag','rimDirection');
end
view(ax,g.view(1),g.view(2));axis(ax,'padded');
if ~g.box,daspect(ax,[1 1 1]);end
xlabel(ax,'x');ylabel(ax,'y');zlabel(ax,'z');
h=title(ax,g.heading,'Color',ink,'Interpreter','none','FontUnits','pixels','FontSize',round(15*scale));
h.Units='pixels';
if h.Extent(3)>max(235,ax.OuterPosition(3)-35)
    if ~isempty(g.rim)
        h.String={'Oriented surface S','Blue normals, orange rim'};
    elseif ~g.box && ~isempty(g.density)
        if isempty(g.normals),h.String={'Scalar f on S','Teal +, red -, grey 0'};
        else,h.String={['Colour = F ' char(183) ' n'],'Blue arrows show n'};end
    end
end
hold(ax,'off');
end
