function qe = q_err(qcmd, qnow)
% Q_ERR 误差四元数 qe = qcmd (x) conj(qnow)，并取标量非负的一支。
qe = q_nrm(q_mul(qcmd, q_cnj(qnow)));
if qe(4) < 0
    qe = -qe;
end
