function st = ts_state0(m)
%TS_STATE0  Virgin internal state of all bars: joint slip dj, hysteretic variable z, last elongation dl, plastic elongation dp.
st.dj = zeros(m.nb,1);  st.z = zeros(m.nb,1);  st.dl = zeros(m.nb,1);  st.dp = zeros(m.nb,1);
end
