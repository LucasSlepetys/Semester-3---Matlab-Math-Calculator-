function rows=Math3InputTex(source,value)
%MATH3INPUTTEX Typeset validated calculator input before symbolic reduction.
% Each operation builds both TeX and a fully grouped expression. Only show
% that structure if MATLAB reads it back as the actual symbolic input.
% Return {} for an unsupported form so the caller can label a fallback.
rows={};
if numel(source)>4096,return;end
tokens=regexp(source,'\(1i\)|[A-Za-z]\w*|(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?|\S','match');
if isempty(tokens) || numel(tokens)>700,return;end
tokens{end+1}='';pos=1;
try
    % Parse each entry independently. A comma in a function call belongs
    % to that call, not to the matrix. Array labels use MATLAB indexing.
    array=strcmp(tokens{1},'[');
    if array,pos=pos+1;end
    rendered=cell(size(value));grouped=cell(size(value));
    for r=1:size(value,1)
        if r>1,consume(';');end
        for c=1:size(value,2)
            if c>1,consume(',');end
            [rendered{r,c},grouped{r,c}]=expression(1,0);
        end
    end
    if array,consume(']');end
    if pos~=numel(tokens),return;end
    if array
        lists=cell(1,size(value,1));
        for r=1:numel(lists),lists{r}=strjoin(grouped(r,:),',');end
        check=['[' strjoin(lists,';') ']'];
    else
        check=grouped{1};
    end
    if isequal(str2sym(check),value),rows=rendered;end
catch
    % A display limitation must never change input validation or the answer.
    rows={};
end

    function [math,code]=expression(minimum,depth)
        if depth>80,error('Math3:Depth','Expression too deeply nested for preview.');end
        tok=tokens{pos};pos=pos+1;
        if any(strcmp(tok,{'+','-'}))
            % Powers bind more tightly than a leading sign.
            [body,inner]=expression(3,depth+1);
            math=[tok body];code=['(' tok inner ')'];
        elseif strcmp(tok,'(')
            [body,inner]=expression(1,depth+1);consume(')');
            math=['\left(' body '\right)'];code=['(' inner ')'];
        elseif isvarname(tok) && strcmp(tokens{pos},'(')
            pos=pos+1;
            args={};parts={};
            while true
                [args{end+1},parts{end+1}]=expression(1,depth+1); %#ok<AGROW>
                if ~strcmp(tokens{pos},','),break;end
                pos=pos+1;
            end
            consume(')');
            code=[tok '(' strjoin(parts,',') ')'];
            arg=strjoin(args,', ');
            switch tok
                case 'exp', math=['e^{' arg '}'];
                case 'sqrt', math=['\sqrt{' arg '}'];
                case 'abs', math=['\left|' arg '\right|'];
                case 'heaviside', math=['H\left(' arg '\right)'];
                case 'dirac', math=['\delta\left(' arg '\right)'];
                otherwise
                    math=['\mathrm{' strrep(tok,'_','\_') '}\left(' arg '\right)'];
            end
        else
            math=atomTex(tok);code=tok;
        end
        while true
            op=tokens{pos};
            switch op
                case {'+','-'},prec=1;
                case {'*','/'},prec=2;
                case '^',prec=4;
                otherwise,break
            end
            if prec<minimum,break;end
            pos=pos+1;
            [rhs,right]=expression(prec+1,depth+1);
            code=['(' code op right ')']; %#ok<AGROW>
            math=binaryTex(math,op,rhs);
        end
    end

    function consume(expected)
        if ~strcmp(tokens{pos},expected),error('Math3:Grouping','Unexpected delimiter.');end
        pos=pos+1;
    end
end

function out=binaryTex(left,op,right)
if ismember(op,'+-*') && ismember(right(1),'+-')
    right=['\left(' right '\right)'];
end
switch op
    case '/'
        out=['\frac{' left '}{' right '}'];
    case '^'
        % An exponential or a previously powered base needs a visible group.
        if contains(left,'^') && ~endsWith(left,'\right)')
            left=['\left(' left '\right)'];
        end
        out=[left '^{' right '}'];
    case '*'
        space='\cdot ';
        if isletter(right(1)) || startsWith(right,{'\pi ','\omega ','\mathrm{','\left('})
            space='\,';
        end
        out=[left space right];
    otherwise
        out=[left op right];
end
end

function out=atomTex(token)
switch token
    case {'(1i)','i','j'},out='j';
    case 'w',out='\omega ';
    case {'w0','w1','w2'},out=['\omega_{' token(2) '}'];
    case {'pi','alpha','beta','phi','tau','theta','sigma'},out=['\' token ' '];
    otherwise
        if isvarname(token)
            if isscalar(token),out=token;
            else,out=['\mathrm{' strrep(token,'_','\_') '}'];end
        elseif ~isempty(regexp(token,'^(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?$','once'))
            out=regexprep(token,'[eE]([+-]?\d+)$','\\times 10^{$1}');
        else
            error('Math3:Token','Cannot typeset this token.');
        end
end
end
