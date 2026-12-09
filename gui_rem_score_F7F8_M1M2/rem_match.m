function [ma, mb] = rem_match(a_on, a_off, b_on, b_off, tol)
% REM_MATCH  Společné pravidlo párování událostí pro celý projekt.
%
%   [ma, mb] = rem_match(a_on, a_off, b_on, b_off, tol)
%
%   Shodné s pravidlem ve validate_against_expert: událost z a a událost z b
%   jsou spárované, pokud se jejich intervaly překrývají po rozšíření o tol
%   na obě strany. Pravidlo je symetrické a není jedna na jednu: jedna
%   událost může mít více protějšků (fragmentace, slévání).
%
%   a_on, a_off, b_on, b_off   začátky a konce, ve vzorcích NEBO v sekundách
%   tol                        tolerance ve stejných jednotkách
%   ma(i)  událost a(i) má alespoň jeden protějšek v b
%   mb(j)  událost b(j) má alespoň jeden protějšek v a
%
%   Bodovou událost (např. klik hodnotitele) zadejte s a_off = a_on.
%   Prázdné a_off nebo b_off se nahradí začátky.

a_on = a_on(:); b_on = b_on(:);
if nargin < 2 || isempty(a_off), a_off = a_on; else, a_off = a_off(:); end
if nargin < 4 || isempty(b_off), b_off = b_on; else, b_off = b_off(:); end
ma = false(size(a_on));
mb = false(size(b_on));
if isempty(a_on) || isempty(b_on), return; end
for i = 1:numel(a_on)
    m = b_on <= a_off(i) + tol & b_off >= a_on(i) - tol;
    if any(m)
        ma(i) = true;
        mb(m) = true;
    end
end
end
