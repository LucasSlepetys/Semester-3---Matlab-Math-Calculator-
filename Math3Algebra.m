function [a,steps,r]=Math3Algebra(mode,varargin)
%MATH3ALGEBRA  Rewrite symbolic expressions without solving an equation.
% Math3('General') opens the calculator. Symbolic Math Toolbox required.
% [a,~,r]=Math3Algebra('rewrite','G(s)=(s+3)/(s^2+3*s+2)','Partial fractions','s')
% [a,~,r]=Math3Algebra('rewrite','(2+j*w)/(1-w^2+j*w)','Real + imaginary')
% Math3Algebra('plot','G(s)=1/(1+s)','Auto','Magnitude','-6','6')
% returns 2D samples. Use the GUI to inspect them on interactive axes.
% Math3Algebra('curve','[cos(t),sin(t),t]','0','2*pi')
% Math3Algebra('surface','z=x+y','0','1','x^2','x')
% Math3Algebra('implicit','x^2+y^2+z^2=1')
% Fourth field of Rewrite expression: names of complex variables (default s). Others are real.
% For a label such as F(w)=..., a is the converted right side. For an
% equality of expressions, a is a cell containing the two converted sides.
% The commands to reproduce the result are in r.commands. Domain exclusions
% of the original input still apply. No commands from the form are executed.
a=[];steps={};r=[];
if nargin==0,Math3('General',@Math3Algebra);return;end
modes={'Rewrite expression','Plot 2D function','Plot parametric curve',...
    'Plot 3D surface','Plot implicit 2D / 3D'};
if isequal(mode,'@modes'),a=modes;return;end
if isequal(mode,'@form')
    switch varargin{1}
        case 1,a=algebraForm();
        case 2,a=plotForm();
        otherwise,a=geometryForm(varargin{1});
    end
    return
end
preview=isequal(mode,'@preview');
viaUI=preview || isequal(mode,'@solve');
if viaUI
    id=varargin{1};v=varargin{2};
elseif isnumeric(mode)
    id=mode;v=varargin;
else
    keys={'rewrite','plot','curve','surface','implicit'};
    id=find(strcmpi(mode,keys)|strcmpi(mode,modes),1);v=varargin;
end
if ~isscalar(id) || ~ismember(id,1:numel(modes))
    error('Math3Algebra:Task','Choose an expression or plotting task from General.')
elseif id>=3
    r=geometryReport(id,v,preview);
elseif id==2
    r=plotReport(v,preview);
else
    r=calculate(v,algebraForm(),preview);
end
if viaUI,a=r;else,a=r.result;end
end

function s=algebraForm()
s.lecture='General';s.answerOnly=true;s.inputFirst=true;
s.labels={'Expression or equation','Output form','Variable for collect or partial fractions','Complex variables (default s)'};
s.heights=[78 35 33 33];
s.hint=['Enter a formula, an equation like F(w)=1/(2+j*w), or a vector [x,y,z]. ' ...
    'For time pieces use t+2, -2 <= t < 1 or t+2 | -2 | 1, one per line. A preset resets all fields.'];
s.note=['Leave the variable blank for automatic selection. Only s is complex by default. ' ...
    'To override, list complex names, e.g. s,z. Other variables are real. Keep the original domain. Phase is undefined at zeros.'];
forms={'Simplify','Expand products and powers','Expand fraction','Reduce fraction',...
    'Combine fractions','Partial fractions','Factor','Collect powers',...
    'Real + imaginary','Magnitude and phase','Complex conjugate','Exponential form','Sine and cosine form'};
s.choices={[],forms,[],[]};
s.presets={'Expand · time equation','Reduce · cancel factors','Partial fractions · Laplace',...
    'Real + imaginary · Fourier','Collect · several variables','Simplify · vector components','Factor · time pieces'};
s.examples={{'f(t)=(2*t-1)*(t+3)^2',forms{2},'',''},...
    {'(x^2-4)/(x-2)',forms{4},'',''},...
    {'G(s)=(2*s+5)/((s+1)*(s+3))',forms{6},'s',''},...
    {'F(w)=(2+j*w)/(1-w^2+j*w)',forms{9},'',''},...
    {'x*y+x*z+x^2*y+2*y',forms{8},'x',''},...
    {'[sin(t)^2+cos(t)^2, (x^2-y^2)/(x-y), exp(j*w)*exp(-j*w)]',forms{1},'',''},...
    {sprintf('t^2-1, -1 <= t < 0\nt^2+2*t+1, 0 <= t <= 1'),forms{7},'',''}};
s.demo=s.examples{1};
end

function r=calculate(v,s,preview)
if isempty(v)||numel(v)>4,error('Math3Algebra:Fields','Enter a formula and choose an output form.');end
v(end+1:4)={''};
for k=1:4,v{k}=strtrim(char(string(v{k})));end
if isempty(v{2}),v{2}='Simplify';end
op=find(strcmpi(v{2},s.choices{2}),1);
if isempty(op),error('Math3Algebra:Form','Choose an output form from the menu.');end
r.status=s.choices{2}{op};r.working={};r.checks={};r.graphs={};r.plot=[];r.preview={};
if contains(v{1},{'<','>','|','≤','≥'}) || ~isempty(regexp(v{1},',\s*t\s*=','once'))
    r=convertPieces(v,s,r,preview);return
end
[text,label]=splitInput(v{1});
names={};exclusions={};
for k=1:numel(text)
    [text{k},ids,den]=readExpression(text{k});
    names=union(names,ids,'stable');
    exclusions=union(exclusions,den,'stable');
end
complexList={'s'};
if ~isempty(v{4})
    complexList=unique(regexp(v{4},'[,\s]+','split'),'stable');
    if ~all(cellfun(@isvarname,complexList)) || any(ismember(complexList,{'i','j','pi'}))
        error('Math3Algebra:Complex','List complex variable names separated by commas, e.g. s,z.');
    end
end
complexNames=intersect(names,complexList,'stable');
realNames=setdiff(names,complexNames,'stable');
r.commands={};
if ~isempty(names)
    vars=sym(zeros(1,numel(names)));
    for k=1:numel(names),vars(k)=sym(names{k});end
    old=assumptions(vars);
    restore=onCleanup(@()restoreNames(vars,old));
    for k=1:numel(vars)
        if ismember(names{k},realNames),assume(vars(k),'real');else,assume(vars(k),'clear');end
    end
    % Explicit symbols also work in functions when a name (e.g. s)
    % coincides with a MATLAB file on the user's path.
    for k=1:numel(names)
        if ismember(names{k},realNames),kind='real';else,kind='clear';end
        r.commands{end+1}=['assume(sym(''' names{k} '''),''' kind ''');'];
    end
end
try
    expr=cellfun(@str2sym,text,'UniformOutput',false);
    for k=1:numel(expr)
        if ~isa(expr{k},'sym') || isempty(expr{k}) || numel(expr{k})>36 || ...
                ~isempty(regexp(char(expr{k}),'\<(NaN|Inf|undefined|infinity|zoo)\>','once'))
            error('Math3Algebra:Invalid','Use a finite formula or a small vector or matrix.');
        end
    end
catch err
    if startsWith(err.identifier,'Math3Algebra:'),rethrow(err);end
    error('Math3Algebra:Invalid','Check the signs, products, parentheses and denominators. Use commas between vector entries.')
end
if numel(expr)==2 && ~isequal(size(expr{1}),size(expr{2}))
    error('Math3Algebra:Size','Both sides of the equation need the same dimensions.');
end
r.input=expr;
r.preview=[{'#What MATLAB read'} inputMath(text,expr,label)];
if ismember('e',names) && any(cellfun(@(x)any(has(x,sym('e')),'all'),expr))
    r.preview{end+1}='!MATLAB read e as a variable. Use exp(...) for the natural exponential.';
end
if preview
    r.status='Preview';r.answer={};r.commands={};return
end
var='';
if ismember(op,[6 8])
    if ~isempty(v{3})
        if ~isvarname(v{3}) || ~ismember(v{3},names)
            error('Math3Algebra:Variable','Enter one variable from the formula, or leave this field blank to select it automatically.');
        end
        var=v{3};
    else
        preferred=intersect({'s','w','t','x','y','z'},names,'stable');
        if ~isempty(preferred),var=preferred{1};
        elseif ~isempty(names),var=names{1};end
    end
end
r.variable=var;
outputs=cell(size(expr));views=cell(size(expr));
for k=1:numel(expr)
    E=expr{k}; value=sym(zeros(size(E))); rows=cell(size(E));
    if numel(expr)>1
        sides={'Left','Right'};r.commands{end+1}=['% ' sides{k} ' side'];
    end
    % Expand each half of a written quotient before MATLAB cancels any
    % shared factors or redistributes an imaginary coefficient.
    halves={};
    if op==3 && isscalar(E),halves=writtenQuotient(text{k},E);end
    if ~isempty(halves)
        N=expand(str2sym(halves{1}));D=expand(str2sym(halves{2}));
        value=N/D;rows{1}={['\frac{' tex(N) '}{' tex(D) '}']};
        cmd={['N = expand(str2sym(''' halves{1} '''))'],...
            ['D = expand(str2sym(''' halves{2} '''))'],'N/D'};
    else
        r.commands{end+1}=['E = str2sym(''' text{k} ''');'];
        for h=1:numel(E)
            [value(h),rows{h},cmd]=convertScalar(E(h),op,var,~isscalar(E),complexNames,names);
        end
    end
    if ~isscalar(E)
        cmd=[{'A = E;','for k = 1:numel(A)','    E = A(k);'} strcatIndent(cmd) {'end'}];
    end
    if op==10
        phi=simplify(angle(E));zerosOfE=isAlways(E==0,'Unknown','false');
        if any(zerosOfE,'all'),phi(zerosOfE)=sym(NaN);end
        outputs{k}=struct('magnitude',simplify(abs(E)),'phase',phi);
    else
        outputs{k}=value;
    end
    views{k}=rows;
    r.commands=[r.commands cmd];
end
r.answer=makeAnswer(views,label,op);
if isscalar(outputs),r.result=outputs{1};else,r.result=outputs;end
r.restrictions={};
for i=1:numel(exclusions)
    q=str2sym(exclusions{i});
    if ~isscalar(q)||isempty(symvar(q))||isAlways(q~=0,'Unknown','false'),continue;end
    % Preserve the original domain, even if str2sym already cancelled a factor.
    if isscalar(outputs) && isscalar(outputs{1}) && ~ismember(op,[9 10])
        [~,b]=numden(outputs{1});
        if isequal(q,b)||isequal(q,-b)||isequal(expand(q-b),sym(0)),continue;end
    end
    r.restrictions{end+1}=[tex(q) '\ne 0'];
end
if ~isempty(r.restrictions),r.answer=[r.answer unique(r.restrictions,'stable')];end
end

function c=strcatIndent(c)
for i=1:numel(c),c{i}=['    ' c{i}];end
end

function halves=writtenQuotient(str,E)
halves={};
if contains(str,'['),return;end
depth=cumsum((str=='(')-(str==')'));
while str(1)=='(' && all(depth(1:end-1)>0)
    str=str(2:end-1);depth=cumsum((str=='(')-(str==')'));
end
pos=find(depth==0 & ismember(str,'+-*/'));
if isempty(pos)||str(pos(end))~='/',return;end
for p=pos
    if ismember(str(p),'+-') && p>1 && ~ismember(str(p-1),'^*/+-'),return;end
end
N=str(1:pos(end)-1);D=str(pos(end)+1:end);
if isequal(str2sym(N)/str2sym(D),E),halves={N,D};end
end

function restoreNames(vars,old)
for k=1:numel(vars),assume(vars(k),'clear');end
if ~isempty(old),assumeAlso(old);end
end

function [out,lines,cmd]=convertScalar(E,op,var,isArray,complexNames,names)
lines={};
switch op
    case 1
        out=simplify(E);cmd={'simplify(E)'};
    case 2
        out=expand(E);cmd={'expand(E)'};
    case 3
        [N,D]=numden(E);N=expand(N);D=expand(D);out=N/D;
        cmd={'[N,D] = numden(E);','expand(N)/expand(D)'};
        if ~isequal(D,sym(1)),lines={['\frac{' tex(N) '}{' tex(D) '}']};end
    case 4
        out=simplifyFraction(E);cmd={'simplifyFraction(E)'};
    case 5
        [N,D]=numden(E);out=N/D;cmd={'[N,D] = numden(E);','N/D'};
        if ~isequal(D,sym(1)),lines={['\frac{' tex(N) '}{' tex(D) '}']};end
    case 6
        if isempty(var)
            out=E;cmd={'E'};
        else
            v=sym(var);
            if has(E,v)
                [N,D]=numden(E);
                if any(~isfinite(double([polynomialDegree(N,v),polynomialDegree(D,v)])))
                    error('Math3Algebra:Partial','Partial fractions require a rational expression in the selected variable.');
                end
            end
            out=partfrac(E,v);cmd={['partfrac(E,sym(''' var '''))']};
        end
    case 7
        [N,D]=numden(E);
        out=prod(factor(N))/prod(factor(D));
        cmd={'[N,D] = numden(E);','prod(factor(N))/prod(factor(D))'};
    case 8
        if isempty(var),out=E;cmd={'E'};
        else,out=collect(E,sym(var));cmd={['collect(E,sym(''' var '''))']};end
    case 9
        if isempty(complexNames)
            R=simplify(real(E));I=simplify(imag(E));
            cmd={'R = simplify(real(E))','I = simplify(imag(E))'};
        else
            [R,I,cmd]=splitComplex(E,complexNames,names);
        end
        out=R+1i*I;cmd{end+1}='R + 1i*I';
        lines={rectangular(R,I),tex(R),tex(I)};
    case 10
        mag=simplify(abs(E));out=E;
        cmd={'M = simplify(abs(E))'};
        if isequal(mag,sym(0)) && ~isArray
            phi='\mathrm{undefined}';
        else
            phi=tex(simplify(angle(E)));
            if isequal(mag,sym(0)),phi='\mathrm{undefined}';end
            cmd{end+1}='phi = simplify(angle(E))';
            if isArray,cmd{end}='if isequal(M,sym(0)), phi = NaN, else, phi = simplify(angle(E)), end';end
        end
        lines={tex(mag),phi};
    case 11
        out=conj(E);cmd={'conj(E)'};
    case 12
        out=rewrite(E,'exp');cmd={'rewrite(E,''exp'')'};
    case 13
        out=rewrite(E,'sincos');cmd={'rewrite(E,''sincos'')'};
end
if isempty(lines),lines={tex(out)};end
end

function [R,I,cmd]=splitComplex(E,ids,names)
% Give every complex variable independent real coordinates before taking
% parts. Otherwise MATLAB may leave real(1/(1+s)) unevaluated.
nr=numel(ids);base=sym(zeros(1,nr));
temp=matlab.lang.makeUniqueStrings([strcat(ids,'_R') strcat(ids,'_I')],names,namelengthmax);
parts=sym(zeros(1,2*nr));original=cell(1,nr);fwd=original;rev=cell(size(temp));
for k=1:2*nr,parts(k)=sym(temp{k});end
old=assumptions(parts);guard=onCleanup(@()restoreNames(parts,old));
for k=1:2*nr,assume(parts(k),'real');end
for k=1:nr
    base(k)=sym(ids{k});original{k}=['sym(''' ids{k} ''')'];
    fwd{k}=[temp{k} '+1i*' temp{k+nr}];
    rev{k}=['real(' original{k} ')'];rev{k+nr}=['imag(' original{k} ')'];
end
Z=subs(E,base,parts(1:nr)+1i*parts(nr+1:end));
R=subs(simplify(real(Z)),parts,[real(base) imag(base)]);
I=subs(simplify(imag(Z)),parts,[real(base) imag(base)]);
args=[',[' strjoin(temp,' ') '],[' strjoin(rev,' ') '])'];
cmd={['syms ' strjoin(temp,' ') ' real'],...
    ['Z = subs(E,[' strjoin(original,' ') '],[' strjoin(fwd,' ') ']);'],...
    ['R = subs(simplify(real(Z))' args],['I = subs(simplify(imag(Z))' args]};
end

function L=makeAnswer(views,label,op)
% Keep each side intact even if constructing an equality would reduce it
% to a logical true/false. Use subscripts for componentwise rewrites.
L={};left=views{1};
for k=1:numel(left)
    p=left{k};name=label;
    if ~isscalar(left)
        if isvector(left),idx=num2str(k);else,[i,j]=ind2sub(size(left),k);idx=sprintf('%d,%d',i,j);end
        if isempty(name),name='E';end
        name=sprintf('{%s}_{%s}',name,idx);
    end
    if numel(views)==2
        q=views{2}{k};
        if ~isscalar(left),L{end+1}=['#Component ' idx];end %#ok<AGROW>
        if op==10
            L=[L {['M_L=' p{1} ',\quad \phi_L=' p{2}],['M_R=' q{1} ',\quad \phi_R=' q{2}]}]; %#ok<AGROW>
        else
            L{end+1}=[p{1} '=' q{1}]; %#ok<AGROW>
        end
    elseif op==10
        if isempty(name),name='E';end
        L=[L {['\left|' name '\right|=' p{1}],['\arg\left(' name '\right)=' p{2}]}]; %#ok<AGROW>
    else
        if op==11 && ~isempty(name),name=sprintf('\\overline{%s}',name);end
        if isempty(name),prefix='';else,prefix=[name '='];end
        L{end+1}=[prefix p{1}]; %#ok<AGROW>
        if op==9 && isscalar(left)
            L=[L {['R=' p{2}],['I=' p{3}]}]; %#ok<AGROW>
        end
    end
end
end

function t=rectangular(R,I)
if isequal(I,sym(0)),t=tex(R);return;end
a=tex(R);b=tex(I);sgn='+';
if startsWith(b,'-') && ~isSymType(I,'plus')
    b=strtrim(b(2:end));sgn='-';
end
if isequal(R,sym(0)),a='';if sgn=='+',sgn='';end,end
if isSymType(I,'plus'),b=['\left(' b '\right)'];end
if strcmp(b,'1'),b='';end
t=[a sgn 'j\,' b];
end

function t=tex(x)
t=latex(x);
t=strrep(t,'\mathrm{heaviside}','H');
t=strrep(t,'\mathrm{i}','j');
t=regexprep(t,'(?<![\d.])1\{\}j','j');
t=strrep(t,'{}j','j');
t=strrep(t,'w\,j','j\omega ');
t=regexprep(t,'(?<![a-zA-Z\\])w(?![a-zA-Z])','\\omega ');
t=strtrim(t);
end

function [parts,label]=splitInput(raw)
if isempty(raw)||numel(raw)>1200
    error('Math3Algebra:Size','Enter a formula or one equation up to 1200 characters.')
end
raw=replace(raw,{'−','–','·','×','÷','ω','π','θ','α','β','σ','²','³','.*','./','.^'},...
    {'-','-','*','*','/','w','pi','theta','alpha','beta','sigma','^2','^3','*','/','^'});
raw=regexprep(raw,'\s+',' ');
parts=regexp(raw,'==?','split');label='';
if numel(parts)>2||any(cellfun(@(x)isempty(strtrim(x)),parts))
    error('Math3Algebra:Equal','Enter one expression or one complete equation with a single equals sign.');
end
if numel(parts)==2
    lhs=regexprep(parts{1},'\s+','');
    % A name on the left labels the result. Other equations keep both sides.
    pieces=regexp(lhs,'^([A-Za-z]\w*)(\([a-zA-Z]\w*(?:,[A-Za-z]\w*)*\))?$','tokens','once');
    if ~isempty(pieces) && (strcmp(pieces{1},'H')||~ismember(pieces{1},knownNames())) && ~ismember(pieces{1},{'pi','i','j'})
        label=regexprep(lhs,'\<w\>','\\omega ');
        parts=parts(2);
    end
end
end

function names=knownNames()
names={'abs','sqrt','exp','log','log10','sin','cos','tan','cot','sec','csc',...
    'asin','acos','atan','atan2','acot','asec','acsc','sinh','cosh','tanh',...
    'coth','sech','csch','asinh','acosh','atanh','acoth','asech','acsch',...
    'real','imag','conj','angle','sign','heaviside','dirac','sinc','erf','erfc',...
    'floor','ceil','round','min','max','H','sgn','delta','ln'};
end

function [str,names,divisors]=readExpression(raw)
% Tokenise mathematical input before str2sym. Disallow MATLAB statements,
% assignments, file operations and arbitrary function calls.
raw=strtrim(raw);
if ~isempty(regexp(raw,'[^a-zA-Z0-9_\s.+*/^(),;\[\]-]','once')) || ...
        contains(raw,{'...','//','**','..'}) || ...
        ~isempty(regexp(raw,'\^\s*[+-]?\s*\d{4,}|[0-9]{100}|[\w.]\s+[\w.]','once'))
    error('Math3Algebra:Syntax','Use mathematical expressions with *, /, ^, parentheses and ordinary variable names.')
end
matrix=startsWith(raw,'[')&&endsWith(raw,']');
if matrix,raw=raw(2:end-1);end
if contains(raw,{'[',']'}) || (~matrix && contains(raw,';'))
    error('Math3Algebra:Matrix','Use [x,y,z] for a vector or [a,b;c,d] for a matrix.');
end
if matrix,raw=regexprep(raw,'\s*;\s*',';');end
seq=regexp(raw,'[A-Za-z]\w*|(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?|\S','match');
if isempty(seq) || numel(seq)>550
    error('Math3Algebra:Size','Enter a nonempty expression with fewer than 550 terms and operators.');
end
% Preserve common numeric products such as 2x, 3j and 2(x+1).
tokens={};names={};allowed=knownNames();
for k=1:numel(seq)
    z=seq{k};
    if k>1 && ((isstrprop(seq{k-1}(1),'digit') || seq{k-1}(1)=='.' || strcmp(seq{k-1},')')) && ...
            (isletter(z(1))||strcmp(z,'(')))
        tokens{end+1}='*'; %#ok<AGROW>
    end
    if isletter(z(1))
        if ~isvarname(z) || ismember(lower(z),{'inf','nan','infinity','undefined','true','false','symtrue','symfalse'})
            error('Math3Algebra:Name','Use finite values and valid symbolic variable names.');
        end
        if k<numel(seq) && strcmp(seq{k+1},'(')
            if strcmp(z,'H'),z='heaviside';
            elseif strcmp(z,'sgn'),z='sign';
            elseif strcmp(z,'delta'),z='dirac';
            elseif strcmp(z,'ln'),z='log';
            elseif ~ismember(z,allowed) && isempty(regexp(z,'^[A-Za-z]\d*$','once'))
                error('Math3Algebra:Function','Unknown function %s. Use * before a parenthesized product.',z)
            end
        elseif ~ismember(z,{'pi','i','j'})
            names{end+1}=z; %#ok<AGROW>
        end
    elseif strcmp(z,'.') || strcmp(z,'_')
        error('Math3Algebra:Symbol','Check decimals and variable names.')
    end
    tokens{end+1}=z; %#ok<AGROW>
end
names=unique(names,'stable');
if numel(names)>48,error('Math3Algebra:Size','Use 48 or fewer variable names.');end
depth=cumsum(strcmp(tokens,'(')-strcmp(tokens,')'));
if any(depth<0) || depth(end)~=0 || any(depth>35)
    error('Math3Algebra:Parentheses','Check the opening and closing parentheses.')
end
if any(strcmp(tokens,';') & depth~=0) || (~matrix && any(strcmp(tokens,',') & depth==0))
    error('Math3Algebra:List','Put vector entries in brackets, e.g. [x,y,z].');
end
% In the course sinc(u) means sin(u)/u. MATLAB uses sin(pi*u)/(pi*u).
for k=fliplr(find(strcmp(tokens,'sinc')))
    if k<numel(tokens) && strcmp(tokens{k+1},'(')
        stop=find((1:numel(tokens))>k+1 & depth==depth(k),1);
        tokens{k+1}='((';tokens{stop}=')/pi)'; %#ok<AGROW>
    end
end
divisors={};
for k=find(strcmp(tokens,'/'))
    i=k+1;
    if i<=numel(tokens)&&ismember(tokens{i},{'+','-'}),i=i+1;end
    if i>numel(tokens),error('Math3Algebra:Denominator','A denominator is missing.');end
    last=i;
    if i<numel(tokens)&&isletter(tokens{i}(1))&&strcmp(tokens{i+1},'('),last=i+1;end
    if startsWith(tokens{last},'(')
        last=find((1:numel(tokens))>last & depth==depth(k),1);
    end
    if ~isempty(last) && any(isletter(strjoin(tokens(i:last),''))) && ...
            (last==numel(tokens) || ~strcmp(tokens{last+1},'^') || ...
            (last+2<=numel(tokens) && ~isempty(regexp(tokens{last+2},'^[1-9]\d*$','once'))))
        divisors{end+1}=strjoin(tokens(i:last),''); %#ok<AGROW>
    end
end
str=strjoin(tokens,'');
if matrix,str=['[' str ']'];end
end

function lines=inputMath(text,expr,label)
% Use the normalized input that str2sym actually received, while its
% variable assumptions are still active. Do not copy the edit field.
lines={};
forms=cell(size(expr));
for side=1:numel(expr)
    forms{side}=Math3InputTex(text{side},expr{side});
    if isempty(forms{side})
        forms{side}=arrayfun(@tex,expr{side},'UniformOutput',false);
        lines={'!Original grouping could not be verified. Showing MATLAB''s simplified form.'};
    end
end
% Keep each array entry on its own row for narrow windows.
for n=1:numel(expr{1})
    row=cellfun(@(x)x{n},forms,'UniformOutput',false);
    if isscalar(expr{1})
        if ~isempty(label),row=[{label} row];end %#ok<AGROW>
    elseif isscalar(expr)
        if isempty(label),label='E';end
        [i,j]=ind2sub(size(expr{1}),n);
        if isvector(expr{1}),idx=num2str(n);else,idx=sprintf('%d,%d',i,j);end
        row=[{['{' label '}_{' idx '}']} row]; %#ok<AGROW>
    end
    lines{end+1}=strjoin(row,'='); %#ok<AGROW>
end
end

function r=convertPieces(v,s,r,preview)
% Use the existing time-interval parser. Algebra changes the formulas only.
raw=regexprep(v{1},'^\s*f\s*\(\s*t\s*\)\s*=\s*','');
[body,intervals]=pieceRows(raw,'t');
r.answer={};r.commands={};r.result=cell(size(body));r.intervals=intervals;
r.preview={'#What MATLAB read'};r.input=cell(size(body));
if preview,r.status='Preview';end
for k=1:numel(body)
    v{1}=body{k};
    a=calculate(v,s,preview);
    r.input{k}=a.input;
    r.preview=[r.preview intervals(k) a.preview(2:end)];
    if ~preview
        r.result{k}=a.result;
        r.answer=[r.answer intervals(k) a.answer];
        r.commands=[r.commands {sprintf('%% Piece %d',k)} a.commands];
    end
end
end

function [body,intervals,defs]=pieceRows(raw,variable)
parts=regexp(strtrim(raw),'[\r\n;]+','split');
parts=parts(~cellfun(@(z)isempty(strtrim(z)),parts));
if isempty(parts)||numel(parts)>16,error('Math3Algebra:Pieces','Use 1 to 16 pieces.');end
body=cell(size(parts));bounds=cell(size(parts));
for k=1:numel(parts)
    row=parts{k};depth=cumsum((row=='(')-(row==')'));
    cut=find(depth==0 & ismember(row,',|'),1);
    if isempty(cut) || cut==1 || any(ismember(row(1:cut-1),'<>≤≥='))
        error('Math3Algebra:Pieces','Use one formula per line with its interval, e.g. t+2, -2 <= t < 1.');
    end
    body{k}=row(1:cut-1);bounds{k}=['0' row(cut:end)];
end
if ~strcmp(variable,'t')
    bounds=regexprep(bounds,['\<' variable '\>'],'t');
end
[intervals,defs]=FourierTransform('@timeintervals',strjoin(bounds,newline));
if ~strcmp(variable,'t')
    if strcmp(variable,'w'),variable='\\omega ';end
    intervals=regexprep(intervals,'(?<![a-zA-Z])t(?![a-zA-Z])',variable);
end
end

function s=plotForm()
s.lecture='General';s.inputFirst=true;s.plotMode=true;
s.labels={'Function or pieces','Horizontal axis','Show','From','To','Sigma (Laplace only)','Parameters (optional)'};
s.pairs=4;s.heights=[80 32 32 32 32 31 32];
s.hint=['One formula per line to compare curves. For pieces use t+2, -2 <= t < 1 or t+2 | -2 | 1. ' ...
    'Use abs(t) <= 1 for a symmetric interval.'];
s.note=['Auto uses your variable and shows magnitude for complex curves. For s, it plots s = sigma + j*w, ' ...
    'with sigma = 0 by default. Choose real s for a different cut. Check the ROC separately. ' ...
    'Set extra values like a=2, T=pi. Unlisted intervals are zero.'];
axesList={'Auto','Time t','Frequency w','Laplace s = sigma + j*w','Real s','Real x'};
views={'Auto','Real part','Imaginary part','Magnitude','Phase (rad)','Real and imaginary','Magnitude and phase','Magnitude (dB)'};
s.choices={[],axesList,views,[],[],[],[]};
s.presets={'Time · gated oscillation','Pieces · triangle','Frequency · filter gain','Laplace · change sigma',...
    'Compare · input and output','Compare · real functions','Frequency · complex components','Laplace · real axis'};
s.examples={{'f(t)=1+cos(3*t), abs(t) <= pi','Auto','Auto','-5','5','',''},...
    {sprintf('t+2, -2 <= t < 0\n2-t, 0 <= t <= 2'),'Auto','Auto','-3','3','',''},...
    {'G(w)=1/(1-w^2+j*sqrt(2)*w)','Auto','Magnitude and phase','-6','6','',''},...
    {'G(s)=1/(s+2)','Auto','Magnitude and phase','-8','8','1',''},...
    {sprintf(['F(w)=2*pi*sinc(pi*w)+pi*sinc(pi*(w-3))+pi*sinc(pi*(w+3))\n' ...
    'Y(w)=-18*sin(pi*w)/(w*(w^2-9)*(1-w^2+j*sqrt(2)*w))']),'Auto','Magnitude','-6','6','',''},...
    {sprintf('sin(x)\na*cos(x)'),'Auto','Auto','-2*pi','2*pi','','a=2'},...
    {'1/(2+j*w)','Auto','Real and imaginary','-8','8','',''},...
    {'1/(s+2)','Real s','Auto','-1.5','6','',''}};
s.demo=s.examples{1};
end

function r=plotReport(v,preview)
s=plotForm();blank={'','Auto','Auto','-10','10','',''};
if isempty(v) || numel(v)>numel(blank),error('Math3Algebra:Plot','Enter a function of one variable.');end
v(end+1:7)=blank(numel(v)+1:7);
for i=1:7
    v{i}=strtrim(char(string(v{i})));if isempty(v{i}),v{i}=blank{i};end
end
axisID=find(strcmpi(v{2},s.choices{2}),1);
viewID=find(strcmpi(v{3},s.choices{3}),1);
if isempty(axisID)||isempty(viewID),error('Math3Algebra:Plot','Choose an axis and a view from the menus.');end
raw=replace(v{1},{'ω','π','−','≤','≥'},{'w','pi','-','<=','>='});
if isempty(raw)||numel(raw)>4000,error('Math3Algebra:Plot','Enter up to 4000 characters of math.');end
[keys,values]=plotParameters(v{7});
r=struct('status','Preview','plot',[],'startGraph',false);
r.answer={};r.working={};r.checks={};r.graphs={};r.preview={'#What MATLAB read'};
piece=contains(raw,{'<','>','|'}) || ~isempty(regexp(raw,',\s*[a-zA-Z]\w*\s*=','once'));
defs=[];labels={};expr={};vars={};axisName='';
if piece
    raw=regexprep(raw,'^\s*[a-zA-Z]\w*\(\s*[a-zA-Z]\w*\s*\)\s*=\s*','');
    % The interval variable is independent of the expression on each row.
    raw=regexprep(raw,'\|\s*([twxs])\s*\|(?=\s*[<>])','abs($1)');
    token=regexp(raw,'(?:abs\(\s*)?\<([twxs])\>(?:\s*\))?\s*[=<>]|[<>]=?\s*([twxs])\>','tokens','once');
    if ~isempty(token),axisName=strjoin(token,'');end
    if isempty(axisName)
        if axisID>1
            axvars={'','t','w','s','s','x'};axisName=axvars{axisID};
        else
            axisName=regexp(raw,'\<[twxs]\>','match','once');
            if isempty(axisName),axisName='t';end
        end
    end
    % Parameter values also apply to bounds such as -T <= t < T.
    for j=1:numel(keys)
        raw=regexprep(raw,['\<' keys{j} '\>'],['(' char(values{j}) ')']);
    end
    [rows,intervals,defs]=pieceRows(raw,axisName);
else
    rows=regexp(raw,'[\r\n]+','split');
    rows=rows(~cellfun(@(x)isempty(strtrim(x)),rows));
end
fmt=algebraForm();
for i=1:numel(rows)
    p=calculate(rows(i),fmt,true);
    if ~piece && numel(rows)>1
        r.preview{end+1}=sprintf('#Curve %d',i);
    end
    if ~isfield(p,'input')||~iscell(p.input)||~isa(p.input{1},'sym')
        error('Math3Algebra:Plot','Enter a formula or label such as y=sin(x) on each line.')
    end
    if piece && (numel(p.input)>1 || ~isscalar(p.input{1}))
        error('Math3Algebra:Plot','Use one scalar function per interval.')
    end
    if piece
        r.preview=[r.preview intervals(i)];
    end
    r.preview=[r.preview p.preview(2:end)];
    for j=1:numel(p.input)
        for k=1:numel(p.input{j})
            E=p.input{j}(k);
            if ~isempty(findSymType(E,'dirac'))
                error('Math3Algebra:Impulse','A Dirac impulse has no finite height. Use Fourier > Generalized transforms for impulses.')
            end
            if ~isempty(keys),E=subs(E,cellfun(@sym,keys,'UniformOutput',false),values);end
            vars=union(vars,arrayfun(@char,symvar(E),'UniformOutput',false),'stable');
            expr{end+1}=E; %#ok<AGROW>
            name=regexpi(rows{i},'^\s*([A-Za-z]\w*(?:\(\w+\))?)\s*=','tokens','once');
            if isempty(name)||numel(p.input)>1||~isscalar(p.input{j})
                labels{end+1}=sprintf('Curve %d',numel(expr)); %#ok<AGROW>
            else
                labels{end+1}=name{1}; %#ok<AGROW>
            end
        end
    end
end
if ~piece && numel(expr)>8,error('Math3Algebra:Plot','Compare up to 8 curves at once.');end
if ~isempty(keys)
    for k=1:numel(keys),r.preview{end+1}=[tex(sym(keys{k})) '=' tex(values{k})];end
end
axvars={'','t','w','s','s','x'};
if axisID>1
    if piece && ~strcmp(axisName,axvars{axisID}),error('Math3Algebra:Plot','Choose an axis matching your intervals.');end
    axisName=axvars{axisID};
elseif isempty(axisName)
    if isempty(vars),axisName='x';else,axisName=vars{1};end
end
if ismember(axisName,keys),error('Math3Algebra:Plot','Do not assign a value to the horizontal variable.');end
if ~isempty(setdiff(vars,{axisName}))
    error('Math3Algebra:Plot','Use one variable per graph. Set any other values under Parameters, for example a=2, T=pi. Found %s.',strjoin(vars,', '));
end
vertical=strcmp(axisName,'s') && axisID~=5;
if piece && vertical
    error('Math3Algebra:Plot','For real inequalities in s choose Real s. For a vertical line write the intervals in w.')
end
if vertical
    if isempty(v{6}),v{6}='0';end
    sigma=plotConstant(v{6});
    if isequal(sigma,sym(0)),r.preview{end+1}='s=j\omega';
    else,r.preview{end+1}=['s=' tex(sigma) '+j\omega'];end
    r.preview{end+1}='!This is a slice of the formula. Its region of convergence is not checked.';
    axisTitle=['\omega (rad/s)     s = ' num2str(double(sigma),6) ' + j\omega'];
elseif strcmp(axisName,'w')
    axisTitle='\omega (rad/s)';
elseif strcmp(axisName,'t')
    axisTitle='t (s)';
elseif strcmp(axisName,'s')
    axisTitle='Real s';
else
    axisTitle=axisName;
end
if preview,return;end
lo=double(plotConstant(v{4}));hi=double(plotConstant(v{5}));
if lo>=hi||~isfinite(hi-lo),error('Math3Algebra:Range','From must be smaller than To. Use two finite numbers or expressions such as -pi and pi.');end
q=sym(axisName);
if vertical
    % Use a temporary real coordinate without changing existing assumptions.
    old=assumptions(q);guard=onCleanup(@()restoreNames(q,old));
    assume(q,'clear');
    coord=sym('math3plotfrequency');
    prior=assumptions(coord);keep=onCleanup(@()restoreNames(coord,prior));
    assume(coord,'real');
    expr=cellfun(@(e)subs(e,q,sigma+1i*coord),expr,'UniformOutput',false);
    q=coord;
end
[x,z,edges]=samplePlot(expr,defs,q,lo,hi);
if viewID==1
    if vertical || any(abs(imag(z(isfinite(z))))>1e-12*abs(z(isfinite(z))))
        viewID=4;
    else
        viewID=2;
    end
end
if viewID==6,views=[2 3];elseif viewID==7,views=[4 5];else,views=viewID;end
r.graphs=s.choices{3}(views);
if isscalar(views)&&viewID==2 && isreal(z),r.graphs={'Function value'};end
if piece,labels={'Piecewise function'};end
r.result=struct('x',x,'y',z,'edges',edges,'views',views,'axis',axisTitle,...
    'labels',{labels},'range',[lo hi],'titles',{r.graphs});
r.status=['2D plot   /   ' strjoin(r.graphs,' + ')];
r.answer={['!Plot range   ' num2str(lo,8) ' to ' num2str(hi,8) '.']};
if piece,r.answer{end+1}='!An open circle excludes an endpoint. A filled dot gives its value.';end
if any(views==5),r.answer{end+1}='!Phase is undefined at zeros and shown in radians.';end
data=r.result;r.startGraph=true;
r.plot=@(ax,n,scale)drawPlot(ax,n,scale,data);
end

function y=plotConstant(raw)
[txt,names]=readExpression(raw);
if ~isempty(names) || numel(txt)>100,error('Math3Algebra:Constant','Use a real number or constant such as 2*pi.');end
y=str2sym(txt);
if ~isscalar(y)||~isempty(symvar(y))||~isfinite(double(y))||~isreal(double(y))
    error('Math3Algebra:Constant','Use a finite real number or constant such as 2*pi.')
end
end

function [keys,values]=plotParameters(raw)
keys={};values={};
if isempty(raw),return;end
parts=regexp(raw,'[,;\r\n]+','split');
for k=1:numel(parts)
    z=regexp(parts{k},'^\s*([a-zA-Z]\w*)\s*=\s*(.+)$','tokens','once');
    if isempty(z)||~isvarname(z{1})||ismember(z{1},[keys {'i','j','pi'}])
        error('Math3Algebra:Parameters','Use each parameter once, e.g. a=2, T=pi.');
    end
    keys{end+1}=z{1};values{end+1}=plotConstant(z{2}); %#ok<AGROW>
end
end

function [x,z,edges]=samplePlot(expr,defs,q,lo,hi)
% Sample once for all views. Each interval end gets an exact sample and
% a neighbour on either side so narrow pieces and jumps remain visible.
x=linspace(lo,hi,2401);
if lo<0 && hi>0,x=unique([x 0]);end
edges=[];
if isempty(defs)
    z=complex(zeros(numel(expr),numel(x)));
    for k=1:numel(expr),z(k,:)=sampleCurve(expr{k},q,x);end
else
    L=double([defs.lo]);U=double([defs.hi]);
    cuts=unique([L U]);cuts=cuts(cuts>=lo & cuts<=hi);
    h=max(8*eps(max(abs(cuts),1)),(hi-lo)*1e-10);
    stops=unique([lo cuts hi]);extra=[];
    for j=1:numel(stops)-1
        extra=[extra linspace(stops(j),stops(j+1),121)]; %#ok<AGROW>
    end
    x=unique([x cuts cuts-h cuts+h extra]);
    x=x(x>=lo & x<=hi);[~,edges]=ismember(cuts,x);
    z=zeros(size(x));used=false(size(x));
    for k=1:numel(defs)
        sel=(x>L(k) | (defs(k).lc & x==L(k))) & (x<U(k) | (defs(k).rc & x==U(k)));
        if defs(k).other,sel=~used;end
        if any(sel),z(sel)=sampleCurve(expr{k},q,x(sel));end
        used=used | sel;
    end
end
z(~isfinite(z))=NaN;
if all(~isfinite(z),'all'),error('Math3Algebra:Plot','No finite values in this range. Check the function and bounds.');end
end

function y=sampleCurve(e,q,x)
if isempty(symvar(e))
    y=repmat(double(e),size(x));return
end
try
    % Numeric code is generated from validated symbolic math only.
    f=matlabFunction(e,'Vars',q);
    y=double(f(x));
    if isscalar(y),y=repmat(y,size(x));end
catch
    error('Math3Algebra:Plot','Cannot sample this function. Use explicit products and a single free variable.')
end
% Fill isolated, removable singularities only when the two-sided limit
% exists. True poles remain breaks (including ones between samples).
missing=find(~isfinite(y));
if numel(missing)<=12
    for j=missing
        try
            a=double(limit(e,q,sym(x(j))));
            if isfinite(a),y(j)=a;end
        catch
            y(j)=NaN;
        end
    end
end
end

function drawPlot(ax,n,scale,g)
x=g.x;z=g.y;mode=g.views(n);
switch mode
    case 2,y=real(z);
    case 3,y=imag(z);
    case 4,y=abs(z);
    case 5
        y=angle(z);
        for k=1:size(z,1)
            mag=abs(z(k,:));mag(~isfinite(mag))=0;
            near=max([0 mag(1:end-1)],[mag(2:end) 0]);
            y(k,mag<=1e-10*near)=NaN;
        end
    case 8,y=20*log10(abs(z));
end
y(~isfinite(z) | ~isfinite(y))=NaN;
cols=[.005 .39 .36;.79 .29 .09;.18 .37 .78;.57 .27 .70;.56 .4 .03;.05 .54 .67;.66 .18 .4;.25 .36 .15];
cla(ax);hold(ax,'on');grid(ax,'on');
ink=[.08 .15 .24];
set(ax,'Color','white','XColor',ink,'YColor',ink,'GridColor',ink,...
    'FontUnits','pixels','FontSize',13*scale,'Box','on','GridAlpha',.15);
for k=1:size(y,1)
    c=cols(k,:);v=y(k,:);breaks=false(1,numel(x)-1);
    if mode==5
        breaks=abs(diff(v))>pi;
    end
    % Break a curve where its values straddle a pole or a step instead of
    % drawing a spurious vertical segment from one branch to the next.
    d=abs(diff(v));neighbour=max([0 d(1:end-1)],[d(2:end) 0]);
    jump=d>15*neighbour & d>1e-8*max(1,max(abs(v),[],'omitnan'));
    pole=v(1:end-1).*v(2:end)<0 & d>1.6*neighbour;
    breaks=breaks | jump | pole;
    for idx=g.edges
        if ~isfinite(v(idx)),continue;end
        for b=[idx-1 idx+1]
            if b<1 || b>numel(x) || ~isfinite(v(b)) || abs(v(b)-v(idx))<=1e-7*max(1,abs(v(idx))),continue;end
            breaks(min(idx,b))=true;
            plot(ax,x(idx),v(b),'o','MarkerSize',6,'Color',c,'MarkerFaceColor','white','HandleVisibility','off');
            plot(ax,x(idx),v(idx),'o','MarkerSize',5,'Color',c,'MarkerFaceColor',c,'HandleVisibility','off');
        end
    end
    ix=(1:numel(x))+[0 cumsum(breaks)];xx=nan(1,ix(end));yy=xx;xx(ix)=x;yy(ix)=v;
    plot(ax,xx,yy,'LineWidth',1.8*scale,'Color',c,'DisplayName',g.labels{k});
end
hold(ax,'off');xlim(ax,g.range);
xlabel(ax,g.axis,'Interpreter','tex');ylabel(ax,g.titles{n},'Interpreter','none');
finite=y(isfinite(y));
if ~isempty(finite)
    bottom=min(finite);top=max(finite);pad=.075*(top-bottom);
    if pad==0,pad=.1*max(1,abs(top));end
    if isfinite(bottom-pad) && isfinite(top+pad),ylim(ax,[bottom-pad top+pad]);end
end
if size(y,1)>1
    legend(ax,'Location','best','Interpreter','none','Color','white','TextColor',ink,'EdgeColor',[.8 .86 .89]);
end
if all(~isfinite(y),'all'),title(ax,'Undefined throughout this interval');end
end


function s=geometryForm(id)
s.lecture='General';s.inputFirst=true;s.plotMode=true;
param='Parameters (optional)';
switch id
    case 3
        s.labels={'Path [x,y] or [x,y,z]','From t','To t',param};
        s.hint='Use [cos(t),sin(t)] or [cos(t),sin(t),t]. Reverse the limits to reverse travel. Presets replace all fields.';
        s.note=['Defaults to 0 through 2*pi. To draw separate pieces enter one vector per line, e.g. [t,t^2], -1 <= t < 1 or [t,t^2] | -1 | 1. ' ...
            'Also accepts abs(t) <= 1. Pieces use their own limits. Set constants like a=2.'];
        s.presets={'2D ellipse','3D helix','2D path in pieces'};
        s.examples={{'[2*cos(t),sin(t)]','0','2*pi',''},...
            {'[a*cos(t),a*sin(t),t/3]','0','4*pi','a=2'},...
            {sprintf('[t,t^2], -2 <= t < 0\n[t,t], 0 <= t <= 2'),'','',''}};
        s.pairs=2;
    case 4
        s.labels={'Height z(x,y) or [x,y,z] in u,v','x or u from','x or u to','y or v from','y or v to',param};
        s.hint='Enter z=x^2-y^2 or a surface like [cos(u),sin(u),v]. The second pair of limits may use x or u. Presets replace all fields.';
        s.note=['Blank limits use -3 to 3. Set constants like a=2. For strips, put one piece per line with x or u limits, ' ...
            'e.g. x+y, -1 <= x < 1 or x+y | -1 | 1. Also accepts abs(x) <= 1. Leave the first pair of limits blank.'];
        s.presets={'Height over a region','Saddle','Parametric cylinder','Parametric sphere'};
        s.examples={{'z=x+y','0','1','x^2','x',''},{'x^2-y^2','-2','2','-2','2',''},...
            {'[a*cos(u),a*sin(u),v]','0','2*pi','0','3','a=2'},...
            {'[cos(u)*sin(v),sin(u)*sin(v),cos(v)]','0','2*pi','0','pi',''}};
        s.pairs=[2 4];
    case 5
        s.labels={'Equation in x,y or x,y,z','x from','x to','y from','y to','z from (3D)','z to (3D)',param};
        s.hint='Use x^2+y^2=4 or x^2+y^2+z^2=4. Include z or set z limits for a 3D surface. Presets replace all fields.';
        s.note=['A formula alone means it equals zero. Blank limits use -3 to 3. Set constants like a=2. ' ...
            'Use continuous equations that change sign across the curve or surface. Fine details may be missed.'];
        s.presets={'2D ellipse','3D ellipsoid','3D vertical plane'};
        s.examples={{'x^2+4*y^2=4','-3','3','-2','2','','',''},...
            {'x^2+2*y^2+3*z^2=a^2','-3','3','-3','3','-3','3','a=2'},...
            {'x+y=1','-2','2','-2','2','-1','1',''}};
        s.pairs=[2 4 6];
    otherwise
        error('Math3Algebra:Task','Choose a graph from General.')
end
s.heights=[65 repmat(32,1,numel(s.labels)-1)];
s.choices=cell(size(s.labels));s.demo=s.examples{1};
end

function r=geometryReport(id,v,preview)
s=geometryForm(id);n=numel(s.labels);
if isempty(v) || numel(v)>n,error('Math3Algebra:Plot','Give the expression, then the limits shown in General.');end
v(end+1:n)={''};
for i=1:n,v{i}=strtrim(char(string(v{i})));end
raw=replace(v{1},{'π','−','≤','≥'},{'pi','-','<=','>='});
if isempty(raw)||numel(raw)>4000,error('Math3Algebra:Plot','Enter a mathematical expression up to 4000 characters.');end
[keys,values]=plotParameters(v{end});
r.status='Preview';r.plot=[];r.startGraph=false;r.answer={};r.working={};r.checks={};
r.graphs={};r.preview={'#What MATLAB read'};r.reuse=cell(0,2);r.result=[];
piece=contains(raw,{'<','>','|'});
if id==3
    coords='t';
elseif id==4
    if contains(raw,'['),coords='uv';else,coords='xy';end
else
    coords='xy';
    if ~isempty(v{6}) || ~isempty(v{7}) || ~isempty(regexp(raw,'\<z\>','once')),coords='xyz';end
end
letters=arrayfun(@(x)x,coords,'UniformOutput',false);
if any(ismember(keys,letters)),error('Math3Algebra:Parameters','Use the limit boxes to set the plotted coordinates.');end
q=sym(zeros(1,numel(coords)));for i=1:numel(q),q(i)=sym(coords(i));end
old=assumptions(q);guard=onCleanup(@()restoreNames(q,old));
for i=1:numel(q),assume(q(i),'real');end
if piece
    if id==5,error('Math3Algebra:Plot','Use one continuous equation. Inequalities describe regions, not level sets.');end
    if ~isempty(v{2}) || ~isempty(v{3}),error('Math3Algebra:Range','The pieces specify their own limits. Clear the first pair of limits.');end
    [rows,intervals,defs]=geometryPieces(raw,coords(1),keys,values);
else
    rows={raw};intervals={};defs=[];
end
if id==3
    defaults={'0','2*pi'};dim=[];
else
    defaults=repmat({'-3','3'},1,numel(coords));dim=3;
    if id==5,dim=numel(coords);end
end
for j=1:numel(defaults)
    if isempty(v{j+1}),v{j+1}=defaults{j};end
end
for j=1:numel(keys),r.preview{end+1}=[tex(sym(keys{j})) '=' tex(values{j})];end
g.id=id;g.parts=cell(1,numel(rows));g.title='';
for k=1:numel(rows)
    row=rows{k};
    if id==5
        % Keep x=y^2 as an equation, even when the LHS looks like a label.
        [sides,~]=splitInput(regexprep(row,'^([^=]+?)(==?)','($1)$2'));
        if numel(sides)==2,row=[sides{1} '=' sides{2}];end
    elseif id==4 && ~contains(row,'[') && ~isempty(regexp(row,'^\s*[xy]\s*=','once'))
        error('Math3Algebra:Surface','Use z=f(x,y) for height. For an equation in other coordinates use Plot implicit 2D / 3D.');
    end
    p=calculate({row},algebraForm(),true);
    if id==5 && any(~cellfun(@isscalar,p.input)),error('Math3Algebra:Implicit','Use one scalar equation.');end
    e=p.input{1};
    if numel(p.input)>1
        if id~=5,error('Math3Algebra:Plot','Use a formula or vector. For an equation choose Plot implicit 2D / 3D.');end
        e=e-p.input{2};
    end
    if id==3 && isempty(dim),dim=numel(e);end
    if id==3 && (~isvector(e)||~ismember(dim,[2 3])||numel(e)~=dim)
        error('Math3Algebra:Curve','Enter [x(t),y(t)] or [x(t),y(t),z(t)] using t. Match dimensions on all pieces.')
    elseif id==4 && ((coords(1)=='x' && ~isscalar(e)) || (coords(1)=='u' && (~isvector(e)||numel(e)~=3)))
        error('Math3Algebra:Surface','Use one height in x,y or three coordinates in u,v.');
    end
    if piece,r.preview{end+1}=intervals{k};end
    r.preview=[r.preview p.preview(2:end)];
    e=geometryValue(e,q,keys,values);
    if ~piece
        label='Expression';
        if id==3,label='Path';elseif id==4 && isscalar(e),label='Height';elseif id==5,label='Left minus right';end
        r.reuse={label,e};
        if isscalar(e)
            if id==4,g.title=['z=' tex(e)];else,g.title=[tex(e) '=0'];end
        else
            g.title=['\mathbf r(' strjoin(letters,',') ')=(' strjoin(arrayfun(@tex,reshape(e,1,[]),'UniformOutput',false),',') ')'];
        end
    end
    if piece
        a=defs(k).lo;b=defs(k).hi;closed=[defs(k).lc defs(k).rc];
    else
        a=geometryBound(v{2},[],keys,values);b=geometryBound(v{3},[],keys,values);
        closed=[true true];
        r.preview{end+1}=geometryInterval(coords(1),a,b);
    end
    if ~isfinite(double(b-a)) || double(a)==double(b) || (id~=3 && double(a)>double(b))
        error('Math3Algebra:Range','Use distinct finite limits and increasing surface ranges.');
    end
    g.parts{k}=struct('e',e,'from',double(a),'to',double(b),'closed',closed);
end
g.dim=dim;g.bounds=cell(1,numel(q)-1);
for j=2:numel(q)
    other=[];if id==4,other=q(1);end
    a=geometryBound(v{2*j},other,keys,values);b=geometryBound(v{2*j+1},other,keys,values);
    if isempty(symvar([a b])) && (~isfinite(double(b-a))||double(b-a)<=0)
        error('Math3Algebra:Range','Each upper limit must exceed the lower limit.')
    end
    g.bounds{j-1}=[a b];r.preview{end+1}=geometryInterval(coords(j),a,b);
end
r.preview{end+1}='!Real Cartesian coordinates. Keep the original domain. A sampled plot may miss small features, holes or poles.';
if preview,return;end
for k=1:numel(g.parts)
    h=g.parts{k};
    switch id
        case 3,h=curveGrid(h,q);
        case 4,h=surfaceGrid(h,q,g.bounds{1});
        case 5,h=implicitGrid(h,q,g.bounds);
    end
    g.parts{k}=h;
end
r.result=g;r.startGraph=true;
switch id
    case 3
        r.graphs={sprintf('%dD curve',dim)};
        r.answer={'!Orange arrows show travel. A hollow endpoint is excluded. Pieces are drawn separately.'};
    case 4
        r.graphs={'3D surface'};
        r.answer={'!The surface uses the selected limits. Points without real, finite coordinates are omitted.'};
    case 5
        r.graphs={sprintf('%dD zero set',dim)};
        r.answer={'!The graph uses a sampled zero contour of the difference between the two sides. Check the original equation and any exclusions.'};
end
r.status=r.graphs{1};r.plot=@(ax,~,scale)drawGeometry(ax,scale,g);
end

function [rows,intervals,defs]=geometryPieces(raw,axisName,keys,values)
% Isolate the last condition outside both vectors and function arguments.
% Let the original piece parser handle open/closed intervals and overlaps.
rows=regexp(raw,'[\r\n]+','split');bounds=cell(size(rows));
for j=1:numel(rows)
    row=rows{j};
    depth=cumsum((row=='(')+(row=='[')-(row==')')-(row==']'));
    cut=find(depth==0 & ismember(row,',|'),1);
    if isempty(cut),error('Math3Algebra:Pieces','Write one piece and its interval on each line.');end
    rows{j}=strtrim(row(1:cut-1));interval=row(cut:end);
    for m=1:numel(keys)
        interval=regexprep(interval,['\<' keys{m} '\>'],['(' char(values{m}) ')']);
    end
    bounds{j}=['0' interval];
end
[~,intervals,defs]=pieceRows(strjoin(bounds,newline),axisName);
for j=1:numel(defs)
    ends=[defs(j).lo defs(j).hi];
    if defs(j).other || ~isempty(symvar(ends)) || ~all(isfinite(double(ends))) || double(ends(1))>=double(ends(2))
        error('Math3Algebra:Pieces','Give each piece a finite interval, with the smaller value first.');
    end
end
end

function e=geometryValue(e,q,keys,values)
if ~isempty(keys),e=subs(e,cellfun(@sym,keys,'UniformOutput',false),values);end
for k=1:numel(e)
    if ~isempty(findSymType(e(k),'dirac')),error('Math3Algebra:Impulse','A Dirac impulse has no finite graph height.');end
end
free=arrayfun(@char,symvar(e),'UniformOutput',false);
allowed=arrayfun(@char,q,'UniformOutput',false);
extra=setdiff(free,allowed);
if ~isempty(extra)
    name=extra{1};
    if ~isempty(regexp(name,'^[xyztuv]{2,}$','once'))
        error('Math3Algebra:Product','%s is one variable. For a product write %s.',name,strjoin(cellstr(name.'), '*'));
    end
    error('Math3Algebra:Plot','Set extra constants under Parameters, for example a=2. Check %s and use sin(x) for functions.',strjoin(extra,', '));
end
end

function a=geometryBound(raw,q,keys,values)
[parts,label]=splitInput(raw);
if numel(parts)~=1 || ~isempty(label),error('Math3Algebra:Range','Write a limit such as -2*pi or x^2, without a label.');end
txt=readExpression(parts{1});a=geometryValue(str2sym(txt),q,keys,values);
if ~isscalar(a)|| (isempty(symvar(a)) && (~isfinite(double(a)) || ~isreal(double(a))))
    error('Math3Algebra:Range','Use one finite real limit per box.')
end
end

function s=geometryInterval(letter,a,b)
if isempty(symvar([a b])) && double(a)>double(b)
    s=[letter '=' tex(a) '\ \to\ ' tex(b)];
else
    s=[tex(a) '\leq ' letter '\leq ' tex(b)];
end
end

function y=geometrySamples(e,q,varargin)
if isempty(symvar(e))
    y=double(e);
else
    fun=matlabFunction(e,'Vars',q);y=double(fun(varargin{:}));
end
if isscalar(y),y=repmat(y,size(varargin{1}));end
if ~isequal(size(y),size(varargin{1}))
    error('Math3Algebra:Plot','The expression must give one value at each sampled point.')
end
y(~isfinite(y)|imag(y)~=0)=NaN;y=real(y);
end

function h=curveGrid(h,q)
% Keep each directed interval separate, including any gaps.
t=linspace(h.from,h.to,1201).';p=zeros(numel(t),numel(h.e));
for k=1:size(p,2),p(:,k)=geometrySamples(h.e(k),q,t);end
ok=all(isfinite(p),2);
p(~ok,:)=NaN;
steps=vecnorm(diff(p),2,2);
% Prevent a spurious straight chord across an isolated pole or a step.
adj=max([0;steps(1:end-1)],[steps(2:end);0]);
crosses=any(p(1:end-1,:).*p(2:end,:)<0,2);
cut=steps>15*adj | (crosses & steps>1.6*adj);
if ~any(isfinite(steps)&~cut)
    error('Math3Algebra:Range','No real curve in that interval. Check the domain and limits.');
end
ix=(1:numel(t)).'+[0;cumsum(cut)];h.points=nan(ix(end),size(p,2));
h.points(ix,:)=p;
end

function h=surfaceGrid(h,q,bounds)
x=linspace(h.from,h.to,141);
lo=geometrySamples(bounds(1),q(1),x);hi=geometrySamples(bounds(2),q(1),x);
% Roundoff at a common endpoint can move a curve by a few ulps.
tol=64*eps(max(abs([lo hi])));
if any(~isfinite([lo hi])) || any(hi<lo-tol) || ~any(hi>lo)
    error('Math3Algebra:Range','Use finite, ordered inner limits across the whole interval. Split where they cross.');
end
U=repmat(x,141,1);V=lo+linspace(0,1,141).'*(hi-lo);V([1 end],:)=[lo;hi];
if isscalar(h.e)
    h.X=U;h.Y=V;h.Z=geometrySamples(h.e,q,U,V);
else
    h.X=geometrySamples(h.e(1),q,U,V);
    h.Y=geometrySamples(h.e(2),q,U,V);
    h.Z=geometrySamples(h.e(3),q,U,V);
end
ok=isfinite(h.X)&isfinite(h.Y)&isfinite(h.Z);
if ~any(ok(1:end-1,1:end-1)&ok(1:end-1,2:end)&ok(2:end,1:end-1)&ok(2:end,2:end),'all')
    error('Math3Algebra:Range','No real surface patch in this range. Check all coordinates and limits.');
end
h.X(~ok)=NaN;h.Y(~ok)=NaN;h.Z(~ok)=NaN;
end

function h=implicitGrid(h,q,bounds)
% Sample the numerator to avoid drawing a zero crossing at a denominator
% sign flip. Remove cells touching sampled undefined points as well.
range=[[h.from h.to];double(vertcat(bounds{:}))];h.range=range;
n=301;if numel(q)==3,n=77;end
axesVals=cell(1,numel(q));grid=axesVals;
for k=1:numel(q),axesVals{k}=linspace(range(k,1),range(k,2),n);end
[grid{:}]=meshgrid(axesVals{:});
[top,bot]=numden(h.e);
F=geometrySamples(top,q,grid{:});G=geometrySamples(bot,q,grid{:});
F(~isfinite(G)|G==0)=NaN;
valid=F(isfinite(F));
if ~isempty(valid) && min(valid)==0 && max(valid)==0
    error('Math3Algebra:Identity','Every sampled point satisfies this equation. Give an equation defining a curve or surface.');
end
if isempty(valid) || min(valid)>0 || max(valid)<0
    error('Math3Algebra:Range','No zero crossing found. Check the equation and ranges. Try removing a repeated power.');
end
if numel(q)==2
    C=contourc(axesVals{1},axesVals{2},F,[0 0]);
    % Store separate branches. Do not join the end of one to the next.
    k=1;h.points=nan(2,size(C,2));
    while k<=size(C,2)
        stop=k+C(2,k);
        h.points(:,k+1:stop)=C(:,k+1:stop);k=stop+1;
    end
    missing=isempty(C);
else
    h.mesh=isosurface(grid{:},F,0);
    missing=isempty(h.mesh.faces);
end
if missing,error('Math3Algebra:Range','No curve or surface resolved. Try a tighter range with values on both sides.');end
end

function drawGeometry(ax,scale,g)
ink=[.10 .18 .27];teal=[0 .39 .38];orange=[.82 .28 .04];
cla(ax,'reset');hold(ax,'on');grid(ax,'on');
set(ax,'Color','white','XColor',ink,'YColor',ink,'ZColor',ink,'GridColor',ink,...
    'FontUnits','pixels','FontSize',round(13*scale),'GridAlpha',.15,'Box','on');
if g.id==3
    for j=1:numel(g.parts)
        h=g.parts{j};P=h.points;args=num2cell(P,1);
        draw=@plot;if g.dim==3,draw=@plot3;end
        draw(ax,args{:},'Color',teal,'LineWidth',2);
        for k=1:2
            idx=1;if k==2,idx=size(P,1);end
            if any(~isfinite(P(idx,:))),continue;end
            pos=num2cell(P(idx,:));face='white';if h.closed(k),face=ink;end
            draw(ax,pos{:},'o','MarkerSize',6,'MarkerEdgeColor',ink,'MarkerFaceColor',face);
        end
        % A short arrow on one uninterrupted section of each curve.
        step=vecnorm(diff(P),2,2);
        walk=find(isfinite(step)&step>0);
        if isempty(walk),continue;end
        i=walk(ceil(.39*numel(walk)));j2=min(i+36,size(P,1));
        if any(~isfinite(step(i:j2-1))),j2=i+1;end
        a=num2cell(P(i,:));b=num2cell(P(j2,:)-P(i,:));
        opts={'Color',orange,'LineWidth',2.4,'MaxHeadSize',1.8};
        if g.dim==3,quiver3(ax,a{:},b{:},0,opts{:});else,quiver(ax,a{:},b{:},0,opts{:});end
    end
    axis(ax,'padded');daspect(ax,[1 1 1]);fallback='Parametric curve with travel direction';
elseif g.id==4
    for j=1:numel(g.parts)
        h=g.parts{j};
        surf(ax,h.X,h.Y,h.Z,'EdgeColor','none','FaceColor','interp','FaceAlpha',.95);
        k=1:10:size(h.X,1);tone=[.24 .41 .49];
        plot3(ax,h.X(:,k),h.Y(:,k),h.Z(:,k),'Color',tone,'LineWidth',.45);
        plot3(ax,h.X(k,:).',h.Y(k,:).',h.Z(k,:).','Color',tone,'LineWidth',.45);
    end
    colormap(ax,parula(128));axis(ax,'padded');fallback='Surface in Cartesian coordinates';
    if numel(h.e)==3,daspect(ax,[1 1 1]);end
else
    h=g.parts{1};
    if g.dim==2
        plot(ax,h.points(1,:),h.points(2,:),'Color',teal,'LineWidth',2);
    else
        patch(ax,'Faces',h.mesh.faces,'Vertices',h.mesh.vertices,'FaceColor',[.13 .66 .61],...
            'EdgeColor','none','FaceAlpha',.9,'FaceLighting','gouraud');
    end
    ranges=h.range+.05*diff(h.range,1,2)*[-1 1];
    xlim(ax,ranges(1,:));ylim(ax,ranges(2,:));if g.dim==3,zlim(ax,ranges(3,:));end
    daspect(ax,[1 1 1]);fallback='Implicit equation';
end
xlabel(ax,'x');ylabel(ax,'y');
if g.dim==3
    view(ax,-37,27);zlabel(ax,'z');
    if g.id==5,camlight(ax,'headlight');end
end
if isempty(g.title) || numel(g.title)>100 || contains(g.title,'\begin')
    title(ax,fallback,'Color',ink,'Interpreter','none');
else
    header=title(ax,['$' g.title '$'],'Color',ink,'Interpreter','latex','FontWeight','normal',...
        'FontUnits','pixels','FontSize',round(16*scale));
    header.Units='pixels';
    if header.Extent(3)>max(200,ax.OuterPosition(3)-30)
        title(ax,fallback,'Color',ink,'Interpreter','none');
    end
end
hold(ax,'off')
end
