function set_light_theme(fig)
    % These plots use colors chosen for white backgrounds. Figure themes
    % were introduced in R2025a.
    if isprop(fig,'Theme')
        fig.Theme = 'light';
    end
end
