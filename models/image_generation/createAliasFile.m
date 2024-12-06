% model_ImageGeneration <--- model_Field2
fileMgr = matlab.alias.AliasFileManager;
addAlias(fileMgr,NewName="model_ImageGeneration",OldNames="model_Field2");
writeAliasFile(fileMgr);

% % Another alias
% fileMgr = matlab.alias.AliasFileManager;
% addAlias(fileMgr,NewName="NewName",OldNames=["OldName1","OldName2"]);
% writeAliasFile(fileMgr);