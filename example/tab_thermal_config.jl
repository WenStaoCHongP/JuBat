# Set the dimensional geometry of one tab. Its two exposed faces cool.
function set_example_tab_geometry!(tab, width, length)
    tab.width = width
    tab.length = length
    tab.area = 2 * width * length
    return tab
end
