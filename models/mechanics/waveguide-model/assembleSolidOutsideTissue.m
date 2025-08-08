function [K, M] = assembleSolidOutsideTissue(K_media, M_media,K_adventitia, M_adventitia)

if isempty(K_adventitia) && isempty(M_adventitia)
    K = K_media; M = M_media;
else

    no_dof_media = (length(K_media.Krr))/3;
    no_dof_adventitia = (length(K_adventitia.Krr))/3;
    no_dof_total = no_dof_media + no_dof_adventitia;
    K.Krr=zeros(3*(no_dof_total-1));
    K.Krt=K.Krr;    K.Krz=K.Krr;   K.Ktt=K.Krr;  K.Ktz=K.Krr;    K.Kzz =K.Krr;
    K.Kr=K.Krr;     K.Kt=K.Krr;    K.Kz=K.Krr;   K.Koo=K.Krr;    M=K.Krr;
    for i = 1:2
        if i==1
            K.Krr(1:3*no_dof_media,1:3*no_dof_media) = K_media.Krr;
            K.Krt(1:3*no_dof_media,1:3*no_dof_media) = K_media.Krt;
            K.Krz(1:3*no_dof_media,1:3*no_dof_media) = K_media.Krz;
            K.Ktt(1:3*no_dof_media,1:3*no_dof_media) = K_media.Ktt;
            K.Ktz(1:3*no_dof_media,1:3*no_dof_media) = K_media.Ktz;
            K.Kzz(1:3*no_dof_media,1:3*no_dof_media) = K_media.Kzz;
            K.Kr(1:3*no_dof_media,1:3*no_dof_media) = K_media.Kr;
            K.Kt(1:3*no_dof_media,1:3*no_dof_media) = K_media.Kt;
            K.Kz(1:3*no_dof_media,1:3*no_dof_media) = K_media.Kz;
            K.Koo(1:3*no_dof_media,1:3*no_dof_media) = K_media.Koo;
            M(1:3*no_dof_media,1:3*no_dof_media) = M_media;
        else
            K.Krr(3*no_dof_media-2:end,3*no_dof_media-2:end) =K.Krr(3*no_dof_media-2:end,3*no_dof_media-2:end) + K_adventitia.Krr;
            K.Krt(3*no_dof_media-2:end,3*no_dof_media-2:end) = K.Krt(3*no_dof_media-2:end,3*no_dof_media-2:end)+K_adventitia.Krt;
            K.Krz(3*no_dof_media-2:end,3*no_dof_media-2:end) = K.Krz(3*no_dof_media-2:end,3*no_dof_media-2:end)+K_adventitia.Krz;
            K.Ktt(3*no_dof_media-2:end,3*no_dof_media-2:end) = K.Ktt(3*no_dof_media-2:end,3*no_dof_media-2:end)+K_adventitia.Ktt;
            K.Ktz(3*no_dof_media-2:end,3*no_dof_media-2:end) = K.Ktz(3*no_dof_media-2:end,3*no_dof_media-2:end)+K_adventitia.Ktz;
            K.Kzz(3*no_dof_media-2:end,3*no_dof_media-2:end) =K.Kzz(3*no_dof_media-2:end,3*no_dof_media-2:end)+ K_adventitia.Kzz;
            K.Kr(3*no_dof_media-2:end,3*no_dof_media-2:end) = K.Kr(3*no_dof_media-2:end,3*no_dof_media-2:end)+ K_adventitia.Kr;
            K.Kt(3*no_dof_media-2:end,3*no_dof_media-2:end) = K.Kt(3*no_dof_media-2:end,3*no_dof_media-2:end)+ K_adventitia.Kt;
            K.Kz(3*no_dof_media-2:end,3*no_dof_media-2:end) = K.Kz(3*no_dof_media-2:end,3*no_dof_media-2:end)+ K_adventitia.Kz;
            K.Koo(3*no_dof_media-2:end,3*no_dof_media-2:end) = K.Koo(3*no_dof_media-2:end,3*no_dof_media-2:end)+ K_adventitia.Koo;
            M(3*no_dof_media-2:end,3*no_dof_media-2:end) = M(3*no_dof_media-2:end,3*no_dof_media-2:end)+M_adventitia;
        end
    end
end

return