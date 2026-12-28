function [answer,work,short] = Math3ExamForm(answer,work,label,value,x,render)
%MATH3EXAMFORM  Optional, verified alternate display for small rational transforms.
% The solver's original value, domains, answer checks and plots stay intact.
short=[];
try
    if isempty(value) || ~isscalar(value) || ~has(value,x),return;end
    raw=char(value);
    if length(raw)>260 || ~contains(raw,'/'),return;end
    % A single common delay can be carried through unchanged.
    core=value;delay=sym(1);
    if contains(raw,'exp(')
        delay=findSymType(value,'exp');
        if ~isscalar(delay) || has(diff(delay,x)/delay,x),return;end
        core=value/delay;
    end
    if ~isempty(regexp(char(core),'[A-Za-z]\w*\(','once')),return;end
    % A real omega encourages conjugate denominators. Work in a free
    % indeterminate q=j*omega instead, and substitute back only at the end.
    % Keep an energy density real and in omega, even if its parent
    % transform is easier to write in terms of j*omega.
    density=startsWith(label,'|');
    fourier=strcmp(char(x),'w') && ~density;
    q=sym('q');
    if has(value,q),return;end
    if fourier
        z=subs(core,x,-1i*q);back=1i*x;
    else
        z=core;q=x;back=x;
    end
    [a,b]=numden(z);
    degrees=double([polynomialDegree(a,q) polynomialDegree(b,q)]);
    if any(~isfinite(degrees) | degrees>8) || degrees(2)<1,return;end
    reduced=simplifyFraction(z);
    [n,d]=numden(reduced);
    % Keep a combined fraction and a version with visible pole factors.
    parts=factor(d,q);
    factored=prod(factor(n,q))/prod(parts);
    options={reduced,factored};
    best=cost(core);winner=[];
    % A single fraction can make nonnegativity easier to read than a
    % difference of fractions, even with a slightly longer denominator.
    if density && isSymType(core,'plus') && count(raw,'/')>1
        best=best+4;
    end
    for k=1:numel(options)
        candidate=subs(options{k},q,back);
        if isequal(candidate,core) || isequal(render(candidate),render(core)),continue;end
        weight=cost(candidate);
        if k==2 && nnz(has(parts,q))>=2
            % Two short first-order factors are useful even at comparable length.
            weight=weight-3;
        end
        if weight<best
            best=weight;winner=options{k};
        end
    end
    if isempty(winner),return;end
    candidate=delay*subs(winner,q,back);
    [oldN,oldD]=numden(value);[newN,newD]=numden(candidate);
    % Prove the identity symbolically in the original variable. Do not
    % authorize a display from sampled values or an inconclusive test.
    if ~isequal(expand(oldN*newD-newN*oldD),sym(0)),return;end
    % numden on the whole expression already cancels common factors.
    % Recover the original denominator from the individual reciprocal
    % powers so that a removable hole cannot disappear unnoticed.
    shownD=sym(1);
    powers=findSymType(core,'power');
    for k=1:numel(powers)
        [~,den]=numden(powers(k));
        shownD=shownD*den;
    end
    if fourier,shownD=subs(shownD,x,-1i*q);end
    [~,finalD]=numden(winner);
    cancelled=simplifyFraction(shownD/finalD);
    [~,extra]=numden(cancelled);
    if has(extra,q),return;end
    common=subs(cancelled,q,back);
    if ~isequal(common,sym(1)) && ~isAlways(common~=0,'Unknown','false')
        return  % Do not drop a real-frequency exclusion or an unknown zero.
    end
    eq=[label '=' render(candidate)];
    step={['#Exam form of ' regexprep(label,'\\omega','w')]};
    if fourier && has(cancelled,q) && isequal(delay,sym(1)) && ~isSymType(core,'plus')
        factorText=['\left(' render(common) '\right)'];
        top=render(newN);bottom=render(newD);
        if isSymType(newN,'plus'),top=['\left(' top '\right)'];end
        if isSymType(newD,'plus'),bottom=['\left(' bottom '\right)'];end
        step=[step {'!Factor the numerator and denominator. Cancel only a factor that cannot vanish for real frequency.',...
            [label '=' render(value)],...
            [render(common) '\ne 0,\qquad \omega\in\mathbb{R}'],...
            [label '=\frac{' top factorText '}{' bottom factorText '}']}];
    elseif fourier
        step=[step {'!Collect the factors in q, then substitute back.',...
            'q=j\omega',[label '=' render(subs(delay,x,-1i*q)*winner)]}];
    else
        step{end+1}='!Combine the fractions over a common denominator and keep useful factors.';
    end
    step=[step {eq,'!Verified by cross multiplication. Keep the original restrictions.'}];
    if ~any(strcmp(answer,'#Exam form')),answer{end+1}='#Exam form';end
    answer{end+1}=eq;
    work=[work step];
    short=candidate;
catch
    % The alternate form is optional. Leave unsupported expressions alone.
end
end

function n=cost(x)
% Count symbols to copy, including the cost of starting another fraction.
s=regexprep(char(x),'\s','');
s=strrep(s,'*1i','j');
n=length(s)+3*nnz(s=='/')+nnz(s=='^');
end
