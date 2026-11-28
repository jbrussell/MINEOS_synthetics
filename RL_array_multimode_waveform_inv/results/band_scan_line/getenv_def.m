function v = getenv_def(n, d)
v = getenv(n); if isempty(v), v = d; end
end
