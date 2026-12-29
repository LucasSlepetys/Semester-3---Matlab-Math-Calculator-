function [a,steps,r]=Math3Algebra(mode,varargin)
%MATH3ALGEBRA  Rewrite symbolic expressions without solving an equation.
% Math3('General') opens the calculator. Symbolic Math Toolbox required.
% [a,~,r]=Math3Algebra('rewrite','G(s)=(s+3)/(s^2+3*s+2)','Partial fractions','s')
% [a,~,r]=Math3Algebra('rewrite','(2+j*w)/(1-w^2+j*w)','Real + imaginary')
% Math3Algebra('plot','G(s)=1/(1+s)','Auto','Magnitude','-6','6')
% returns 2D samples. Use the GUI to inspect them on interactive axes.
% Fourth field of Rewrite expression: names of complex variables (default s). Others are real.
% For a label such as F(w)=..., a is the converted right side. For an
% equality of expressions, a is a cell containing the two converted sides.
% The commands to reproduce the result are in r.commands. Domain exclusions
% of the original input still apply. No commands from the form are executed.
a=[];steps={};r=[];
if nargin==0,Math3('General',@Math3Algebra);return;end
modes={'Rewrite expression','Plot 2D function'};
if isequal(mode,'@modes'),a=modes;return;end
if isequal(mode,'@form')
    if varargin{1}==2,a=plotForm();else,a=algebraForm();end
    return
end
preview=isequal(mode,'@preview');
viaUI=preview || isequal(mode,'@solve');
if viaUI
    id=varargin{1};v=varargin{2};
elseif isequal(mode,1) || any(strcmpi(string(mode),["rewrite",modes{1}]))
    id=1;v=varargin;
elseif isequal(mode,2) || any(strcmpi(string(mode),["plot",modes{2}]))
    id=2;v=varargin;
else
    error('Math3Algebra:Task','Choose Rewrite expression or Plot 2D function.')
end
if id==2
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

