%%% Get COBALT data
function ENVR = get_ESM_1meso_empHPloss(ESM,GRD,ID,DY)

    %% Get data
    ENVR.Tp(:,1)  = ESM.Tp(ID,DY);
    ENVR.Tb(:,1)  = ESM.Tb(ID,DY);
    ENVR.Zm(:,1)  = ESM.Zm(ID,DY) ;
    ENVR.det(:,1) = ESM.det(ID,DY);
    ENVR.fZl(:,1) = zeros(length(ID),1);
    ENVR.fZb(:,1) = zeros(length(ID),1);
    ENVR.H(:,1)   = GRD.Z(ID);
    
    % HP loss is an empirical fitted fn of biomass and temp from COBALT
    ENVR.dZm(:,1) = 10 .^ (-2.925 + 1.964.*log10(ENVR.Zm(:,1)+eps) + 1.958e-2.*ENVR.Tp(:,1));
    
end
